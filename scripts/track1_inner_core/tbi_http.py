#!/usr/bin/env python3
"""Minimal pure-Python HTTP byte-range Tabix (.tbi) + BGZF VCF slice fetcher.
Open data only. Tracks exact downloaded bytes."""
import gzip, io, os, struct, urllib.request, zlib

def _http_get(url, start=None, end=None, timeout=60):
    req = urllib.request.Request(url)
    req.add_header("User-Agent", "GhostDNA2-Research/1.0")
    if start is not None and end is not None:
        req.add_header("Range", f"bytes={start}-{end}")
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()

def load_tbi(tbi_url, cache_path=None):
    """Download & parse a .tbi file into bin/linear index structures. Returns (tbi_dict, bytes_dl)."""
    if cache_path and os.path.exists(cache_path):
        raw = open(cache_path, "rb").read()
        dl = 0
    else:
        raw = _http_get(tbi_url)
        dl = len(raw)
        if cache_path:
            os.makedirs(os.path.dirname(cache_path), exist_ok=True)
            with open(cache_path, "wb") as f:
                f.write(raw)
    data = gzip.decompress(raw)
    off = 0
    magic = data[off:off+4]; off += 4
    assert magic == b"TBI\x01", f"Bad TBI magic: {magic}"
    n_ref, fmt, col_seq, col_beg, col_end, meta, skip, l_nm = struct.unpack_from("<8i", data, off)
    off += 32
    names_raw = data[off:off+l_nm]; off += l_nm
    names = [n.decode("utf-8") for n in names_raw.split(b"\x00") if n]
    refs = {}
    for i in range(n_ref):
        n_bin, = struct.unpack_from("<i", data, off); off += 4
        bins = {}
        for _ in range(n_bin):
            b, n_chunk = struct.unpack_from("<Ii", data, off); off += 8
            chunks = []
            for _ in range(n_chunk):
                c_beg, c_end = struct.unpack_from("<QQ", data, off); off += 16
                chunks.append((c_beg, c_end))
            bins[b] = chunks
        n_intv, = struct.unpack_from("<i", data, off); off += 4
        ioff = struct.unpack_from(f"<{n_intv}Q", data, off) if n_intv else ()
        off += 8 * n_intv
        refs[names[i]] = (bins, ioff)
    return {"names": names, "refs": refs}, dl

def reg2bins(beg, end):
    """SAM/Tabix 0-based half-open [beg, end) -> list of overlapping bin IDs."""
    end -= 1
    out = [0]
    for k in range(1 + (beg >> 26), 2 + (end >> 26)): out.append(k)
    for k in range(9 + (beg >> 23), 10 + (end >> 23)): out.append(k)
    for k in range(73 + (beg >> 20), 74 + (end >> 20)): out.append(k)
    for k in range(585 + (beg >> 17), 586 + (end >> 17)): out.append(k)
    for k in range(4681 + (beg >> 14), 4682 + (end >> 14)): out.append(k)
    return out

def _bgzf_decompress_stream(raw_bytes, start_uoff=0):
    """Decompress concatenated BGZF blocks from raw_bytes; return text lines."""
    pos = 0
    n = len(raw_bytes)
    out = bytearray()
    first = True
    while pos + 18 <= n:
        if raw_bytes[pos] != 31 or raw_bytes[pos+1] != 139:
            break
        flg = raw_bytes[pos+3]
        xlen = struct.unpack_from("<H", raw_bytes, pos+10)[0]
        # parse BSIZE from subfield BC
        bsize = None
        ep = pos + 12
        eend = ep + xlen
        while ep + 4 <= eend:
            si1, si2, slen = struct.unpack_from("<BBH", raw_bytes, ep)
            if si1 == 66 and si2 == 67 and slen == 2:
                bsize = struct.unpack_from("<H", raw_bytes, ep+4)[0] + 1
                break
            ep += 4 + slen
        if bsize is None or pos + bsize > n:
            break
        cdata = raw_bytes[pos + 12 + xlen : pos + bsize - 8]
        block = zlib.decompress(cdata, -15)
        if first and start_uoff:
            out.extend(block[start_uoff:])
            first = False
        else:
            out.extend(block)
            first = False
        pos += bsize
    return out.decode("utf-8", errors="replace")

def fetch_vcf_header(vcf_url):
    """Fetch first 128 KB of a BGZF VCF to extract the #CHROM header line."""
    raw = _http_get(vcf_url, 0, 131071)
    txt = _bgzf_decompress_stream(raw, 0)
    for line in txt.splitlines():
        if line.startswith("#CHROM"):
            return line.split("\t"), len(raw)
    # fallback: fetch 512 KB if header is huge
    raw = _http_get(vcf_url, 0, 524287)
    txt = _bgzf_decompress_stream(raw, 0)
    for line in txt.splitlines():
        if line.startswith("#CHROM"):
            return line.split("\t"), len(raw)
    raise RuntimeError("Could not find #CHROM header")

def fetch_vcf_region(vcf_url, tbi, chrom, start_1b, end_1b):
    """Fetch VCF lines in 1-based inclusive [start_1b, end_1b]. Returns (lines, bytes_dl)."""
    ref = tbi["refs"].get(chrom) or tbi["refs"].get(chrom.replace("chr", "")) or tbi["refs"].get("chr" + chrom)
    if ref is None:
        return [], 0
    bins, ioff = ref
    beg0 = max(0, start_1b - 1)
    end0 = end_1b
    min_voff = ioff[beg0 >> 14] if (beg0 >> 14) < len(ioff) else 0
    chunks = []
    for b in reg2bins(beg0, end0):
        for c_beg, c_end in bins.get(b, ()):
            if c_end > min_voff:
                chunks.append((max(c_beg, min_voff), c_end))
    if not chunks:
        return [], 0
    chunks.sort()
    # merge nearby byte ranges (within 64 KB)
    ranges = []
    for c_beg, c_end in chunks:
        b_start = c_beg >> 16
        b_end = (c_end >> 16) + 65536  # include full last BGZF block (max 64KB)
        u_start = c_beg & 0xFFFF
        if ranges and b_start <= ranges[-1][1] + 65536:
            ranges[-1] = (ranges[-1][0], max(ranges[-1][1], b_end), ranges[-1][2])
        else:
            ranges.append((b_start, b_end, u_start))
    lines = []
    total_dl = 0
    for b_start, b_end, u_start in ranges:
        raw = _http_get(vcf_url, b_start, b_end)
        total_dl += len(raw)
        txt = _bgzf_decompress_stream(raw, u_start)
        for line in txt.splitlines():
            if not line or line[0] == "#":
                continue
            parts = line.split("\t", 3)
            if len(parts) < 3:
                continue
            try:
                p = int(parts[1])
            except ValueError:
                continue
            if p < start_1b:
                continue
            if p > end_1b:
                break
            lines.append(line)
    return lines, total_dl

if __name__ == "__main__":
    # Quick smoke test on chr1:19640000-19660000
    url = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
    tbi, d1 = load_tbi(url + ".tbi", "/tmp/test_chr1.tbi")
    hdr, d2 = fetch_vcf_header(url)
    lines, d3 = fetch_vcf_region(url, tbi, "1", 19640000, 19660000)
    print(f"1KG chr1 header cols={len(hdr)}, lines={len(lines)}, bytes={d1+d2+d3:,}")
    durl = "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Denisova/chr1_mq25_mapab100.vcf.gz"
    dtbi, d4 = load_tbi(durl + ".tbi", "/tmp/test_den1.tbi")
    dlines, d5 = fetch_vcf_region(durl, dtbi, "1", 19640000, 19660000)
    print(f"Den3 chr1 lines={len(dlines)}, bytes={d4+d5:,}")

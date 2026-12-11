#!/usr/bin/env python3
"""Build the input files that dev/golden/cases.txt reads ($C in the cases).

    python3 make_corpus.py OUTDIR --tidk BIN [--abr F] [--abr-telreads F] [--abr-reads F]
                                             [--aci F] [--aci-reads F]

Most files are made here: synthetic FASTA with telomeres and edge cases (fixed seeds), and
gzip/BGZF copies that are truncated, corrupted or concatenated. Five come from Darwin Tree of
Life data; the defaults are their paths on the Sanger farm:

    abr.fa.gz           Abrostola tripartita assembly, GCA_905340225.1 (ilAbrTrip1.1)
    abr_telreads.fa.gz  3,659 ilAbrTrip1 PacBio HiFi reads aligned to the chromosome ends
    abr_rawreads.fa.gz  the first 20,000 reads of ilAbrTrip1 HiFi run m64097_200912_185454
    aci.fa.gz           Acidia cognata assembly, idAciCogn1.1 hap1
    aci_reads.fa.gz     the first 50,000 reads of idAciCogn1 HiFi run m84098_240419_115821_s4

A source that can't be read is left out with a warning, and the cases that use it then fail the
same way with either binary. small.fa (five Abrostola sequences) and everything made from it need
--abr. BIN (any tidk) writes the three TSV files that the `plot` cases draw.

The output is deterministic for a given Python and zlib, but compressed files from another zlib
can differ in their bytes, and so can where the corrupted files break. Compare two binaries on
the same corpus, rather than against outputs made from another copy of it.
"""
import argparse
import gzip
import os
import random
import shutil
import struct
import subprocess
import sys
import tempfile
import zlib

FARM = "/lustre/scratch122/tol"
DEFAULTS = {
    "abr": f"{FARM}/data/4/7/a/4/3/7/Abrostola_tripartita/assembly/release/ilAbrTrip1.1/insdc/GCA_905340225.1.fa.gz",
    "abr_telreads": f"{FARM}/teams/blaxter/users/mb39/tmp/lep_ends/abr_reads/tel_reads.fa.gz",
    "abr_reads": f"{FARM}/data/4/7/a/4/3/7/Abrostola_tripartita/genomic_data/ilAbrTrip1/pacbio/fasta/m64097_200912_185454.ccs.bc1009_BAK8A_OA--bc1009_BAK8A_OA.trim.fasta.gz",
    "aci": "/data/tol/data/darwin/insects/Acidia_cognata/assembly/curated/idAciCogn1.1/idAciCogn1.hap1.1.primary.fa.gz",
    "aci_reads": "/data/tol/data/darwin/insects/Acidia_cognata/genomic_data/idAciCogn1/pacbio/fasta/m84098_240419_115821_s4.ccs.bc2055.rmdup.trim.fasta.gz",
}
# the Abrostola sequences in small.fa: three chromosomes, an unplaced contig, the mitogenome
SMALL_IDS = {"HG996506.1", "HG996516.1", "HG996493.1", "HG996517.1", "CAJPHX010000001.1"}


def gz(data):
    return gzip.compress(data, compresslevel=6, mtime=0)


def bgzf(data, block=65280):
    """BGZF as bgzip writes it: 65,280-byte blocks at zlib level 6, then the EOF block."""
    out = []
    for chunk in [data[i:i + block] for i in range(0, len(data), block)] + [b""]:
        c = zlib.compressobj(6, zlib.DEFLATED, -15)
        cdata = c.compress(chunk) + c.flush()
        header = struct.pack("<4BI2BH2BHH", 0x1F, 0x8B, 8, 4, 0, 0, 0xFF, 6,
                             ord("B"), ord("C"), 2, len(cdata) + 25)
        out.append(header + cdata + struct.pack("<II", zlib.crc32(chunk), len(chunk)))
    return b"".join(out)


def fasta_records(path):
    """(header line without '>', sequence) of each record of a FASTA file, gzipped or not."""
    with open(path, "rb") as f:
        gzipped = f.read(2) == b"\x1f\x8b"
    with (gzip.open if gzipped else open)(path, "rb") as f:
        head, seq = None, []
        for line in f:
            line = line.rstrip(b"\r\n")
            if line.startswith(b">"):
                if head is not None:
                    yield head, b"".join(seq)
                head, seq = line[1:], []
            else:
                seq.append(line)
        if head is not None:
            yield head, b"".join(seq)


def wrap(records, width=60):
    out = []
    for head, seq in records:
        out.append(b">" + head + b"\n")
        out.extend(seq[i:i + width] + b"\n" for i in range(0, len(seq), width))
    return b"".join(out)


def edge_fa():
    """edge.fa and edge_crlf.fa: telomeres and the cases around them."""
    random.seed(7)

    def rnd(n, at=0.5):
        return "".join(random.choice("AT" if random.random() < at else "CG") for _ in range(n))

    def tel(u, n):
        return u * n

    def mut(s, rate):
        s = list(s)
        for i in range(len(s)):
            r = random.random()
            if r < rate / 3:
                s[i] = random.choice("ACGT")
            elif r < 2 * rate / 3:
                s[i] = ""
            elif r < rate:
                s[i] = s[i] + random.choice("ACGT")
        return "".join(s)

    recs = []
    # clean telomeres at both ends (C-rich start, G-rich end)
    recs.append(("clean_tel both ends", tel("CCTAA", 800) + rnd(60000) + tel("TTAGG", 900)))
    # lowercase (soft-masked) telomere, mixed case
    recs.append(("lowercase_tel", tel("cctaa", 700) + rnd(30000).lower() + rnd(20000) + tel("ttAgg", 500)))
    # noisy telomeres (5% and 8% errors), plant unit
    recs.append(("noisy_plant", mut(tel("CCCTAAA", 600), 0.05) + rnd(40000) + mut(tel("TTTAGGG", 600), 0.08)))
    # N gaps and IUPAC codes
    recs.append(("gaps_iupac", "N" * 500 + tel("CCTAA", 300) + "N" * 2000 + rnd(15000) + "RYKMSWNNNN" * 50
                 + rnd(15000) + tel("TTAGG", 300) + "N" * 100))
    # very short sequences
    for n in (0, 1, 4, 5, 11, 199, 200, 999):
        recs.append((f"short_{n}", (tel("TTAGG", n // 5 + 1))[:n]))
    # telomere 3 kb from the start; the wrong strand at the end
    recs.append(("offset_wrongstrand", rnd(3000) + tel("CCTAA", 400) + rnd(50000) + tel("CCTAA", 400)))
    # palindromic unit AATT and simple repeats
    recs.append(("palindromic", tel("AATT", 2000) + rnd(30000) + tel("A", 5000) + rnd(10000) + tel("AT", 3000)
                 + rnd(5000) + tel("AATT", 2000)))
    # satellite caps (long units) at the ends
    sat = rnd(171)
    sat2 = rnd(2400)
    recs.append(("satellite_caps", mut(sat * 60, 0.02) + rnd(80000) + mut(sat2 * 6, 0.01) + rnd(40000)
                 + mut(sat * 70, 0.02)))
    # telomere interrupted by insertions (TE-like), as in Lepidoptera
    te = rnd(4000)
    recs.append(("interrupted", tel("CCTAA", 100) + te + tel("CCTAA", 200) + rnd(1500) + tel("CCTAA", 150)
                 + rnd(60000) + tel("TTAGG", 300) + te + tel("TTAGG", 120)))
    # exactly the window, and one more
    recs.append(("exact_10000", tel("CCTAA", 400) + rnd(10000 - 4000) + tel("TTAGG", 400)))
    recs.append(("exact_10001", tel("CCTAA", 400) + rnd(10001 - 4000) + tel("TTAGG", 400)))
    # a repeated id
    recs.append(("clean_tel duplicate id", tel("CCTAA", 100) + rnd(20000)))
    # two telomere units at each end
    recs.append(("two_units", tel("CCCTAA", 500) + tel("CCTAA", 300) + rnd(40000) + tel("TTAGGG", 400)
                 + tel("TTGGG", 200)))
    # a long 12-mer repeat
    recs.append(("kmer12", tel("ACGTTGCAAGTC", 400) + rnd(30000) + tel("GACTTGCAACGT", 400)))

    edge = "".join(f">{name}\n" + "".join(s[i:i + 61] + "\n" for i in range(0, len(s), 61)) for name, s in recs)
    # CRLF line ends, 100 bases a line and a blank line after each record
    crlf = "".join(f">{name}\r\n" + "".join(s[i:i + 100] + "\r\n" for i in range(0, len(s), 100)) + "\r\n"
                   for name, s in recs[:6])
    return edge.encode(), crlf.encode()


def weird_fa():
    """Malformed and unusual FASTA: odd headers, whitespace, non-ASCII bytes, no final newline."""
    random.seed(11)

    def rnd(n):
        return "".join(random.choice("ACGT") for _ in range(n))

    def tel(u, n):
        return u * n

    p = []
    p.append(b">\n" + (tel("CCTAA", 300) + rnd(3000)).encode() + b"\n")  # empty id
    p.append(b"> leading space id\n" + (tel("CCTAA", 250) + rnd(2000)).encode() + b"\n")
    p.append(b">id\twith tab\tdesc\n" + rnd(2500).encode() + b"\n")
    p.append(b">id2  two  spaces  \n" + rnd(1200).encode() + b"   \n" + rnd(800).encode() + b"\t\x0b\x0c \n")
    p.append(b">lead_ws\n   " + rnd(900).encode() + b"\n  " + tel("TTAGG", 80).encode() + b"\n")
    p.append(b">internal_spaces\nACGT ACGT TTAGG TTAGG\n" + tel("TTAGG", 100).encode() + b" "
             + tel("TTAGG", 100).encode() + b"\n")
    p.append(b">semicolon\n;comment line\n" + tel("CCTAA", 200).encode() + b"\n;another\n" + rnd(700).encode() + b"\n")
    p.append(b">nbsp_end\n" + rnd(600).encode() + b"\xc2\xa0\n" + tel("TTAGG", 60).encode() + b"\xe2\x80\x83\n")
    p.append(b">nbsp_mid\n" + rnd(300).encode() + b"\xc2\xa0" + rnd(300).encode() + b"\n")
    p.append(b">blank_lines\n\n" + rnd(500).encode() + b"\n\n\n" + tel("TTAGG", 50).encode() + b"\n\n")
    p.append(b">lower mixed\n" + (tel("cctaa", 120) + rnd(1500).lower() + tel("TtAgG", 120)).encode() + b"\n")
    p.append(b">cr_only\r" + rnd(400).encode() + b"\r\n" + rnd(400).encode() + b"\r\r\n")
    p.append(b">\xe2\x98\x83snowman id \xc3\xa9desc\n" + tel("CCTAA", 100).encode() + b"\n")
    p.append(b">last_no_newline\n" + (rnd(1000) + tel("TTAGG", 300)).encode())
    return {
        "weird.fa": b"".join(p),
        # a bare '>' between records
        "stop.fa": b">a\n" + tel("CCTAA", 200).encode() + b"\n>\n>b\n" + tel("TTAGG", 200).encode() + b"\n",
        "blankstart.fa": b"\n>a\nTTAGGTTAGG\n",
        "header_eof.fa": b">a\n" + tel("TTAGG", 100).encode() + b"\n>lastheader",
        "unicode_seq.fa": b">u\n" + ("é" * 7000).encode() + b"TTAGG" * 200 + b"\n",
        "nonascii.fa": b">bad_utf8 \xc3\x28 desc\nACGT\xff\xfeTTAGGTTAGG\n>ok\nTTAGGTTAGGTTAGG\n",
        "empty.fa": b"",
        "noheader.fa": b"no header line\nACGT\n",
    }


def bgzf_variants(d, edge_gz):
    """Broken and concatenated BGZF, from small.bgz.fa.gz (d)."""
    offs, p = [], 0
    while p < len(d):
        offs.append(p)
        p += int.from_bytes(d[p + 16:p + 18], "little") + 1
    mid = offs[len(offs) // 2]
    out = {}
    x = bytearray(d)
    for i in range(mid + 100, mid + 140):
        x[i] ^= 0xA5
    out["bgz_corrupt.fa.gz"] = bytes(x)  # inflate or CRC failure in a middle block
    x = bytearray(d)
    x[mid + 12] = ord("X")
    out["bgz_notbc.fa.gz"] = bytes(x)  # a middle block that is gzip but no longer BGZF
    x = bytearray(d)
    x[offs[len(offs) // 3] + len(d) // 10 % 1000 + 30] ^= 0x01
    out["bgz_bitflip.fa.gz"] = bytes(x)  # one bit flipped a third of the way in
    out["bgz_trunc.fa.gz"] = d[:mid + 5000]  # cut inside a block
    out["bgz_trunc_at_block.fa.gz"] = d[:mid]  # cut at a block boundary
    out["bgz_then_gz.fa.gz"] = d + edge_gz
    out["gz_then_bgz.fa.gz"] = edge_gz + d
    out["bgz_garbage.fa.gz"] = d + b"garbage after the end\n"
    out["bgz_eofonly.fa.gz"] = d[-28:]
    out["bgz_noeof.fa.gz"] = d[:-28]
    out["bgz_header_only.fa.gz"] = d[:18]
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("outdir")
    ap.add_argument("--tidk", required=True, help="a tidk binary, to write the plot inputs")
    for k, v in DEFAULTS.items():
        ap.add_argument("--" + k.replace("_", "-"), default=v)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    made, skipped = [], []

    def write(name, data):
        with open(os.path.join(a.outdir, name), "wb") as f:
            f.write(data)
        made.append(name)

    def readable(key, name):
        path = getattr(a, key)
        if os.access(path, os.R_OK):
            return path
        skipped.append(f"{name} (can't read {path})")
        return None

    def head_reads(src, n):
        recs = []
        for rec in fasta_records(src):
            if len(recs) == n:
                break
            recs.append(rec)
        return gz(wrap(recs))

    # Tree of Life data
    for key, name in (("abr", "abr.fa.gz"), ("abr_telreads", "abr_telreads.fa.gz"), ("aci", "aci.fa.gz")):
        src = readable(key, name)
        if src:
            shutil.copyfile(src, os.path.join(a.outdir, name))
            made.append(name)
    for key, name, n in (("abr_reads", "abr_rawreads.fa.gz", 20000), ("aci_reads", "aci_reads.fa.gz", 50000)):
        src = readable(key, name)
        if src:
            write(name, head_reads(src, n))

    edge, crlf = edge_fa()
    edge_gz = gz(edge)
    write("edge.fa", edge)
    write("edge_crlf.fa", crlf)
    write("edge.fa.gz", edge_gz)
    write("edge.bgz.fa.gz", bgzf(edge))
    write("notgz.fa.gz", edge)  # plain FASTA named .gz
    write("gz_noext.fa", edge_gz)  # gzip named .fa
    for name, data in weird_fa().items():
        write(name, data)
    write("weird.fa.gz", gz(open(os.path.join(a.outdir, "weird.fa"), "rb").read()))
    write("empty.fa.gz", gz(b""))
    write("zero.fa.gz", b"")  # an empty file named .gz

    if "abr.fa.gz" in made:
        small = [r for r in fasta_records(os.path.join(a.outdir, "abr.fa.gz")) if r[0].split()[0].decode() in SMALL_IDS]
        small_fa = wrap(small)
        small_gz = gz(small_fa)
        small_bgz = bgzf(small_fa)
        write("small.fa", small_fa)
        write("small_oneline.fa", wrap(small, width=1 << 40))
        write("small.fa.gz", small_gz)
        write("multi.fa.gz", small_gz + edge_gz)  # two gzip members
        write("trunc.fa.gz", small_gz[:3000000])
        x = bytearray(small_gz)
        for i in range(500000, 500050):
            x[i] ^= 0x5A
        write("corrupt.fa.gz", bytes(x))
        x = bytearray(small_gz)
        x[4000000:4020000] = bytes(20000)
        write("corrupt2.fa.gz", bytes(x))
        write("small.bgz.fa.gz", small_bgz)
        for name, data in bgzf_variants(small_bgz, edge_gz).items():
            write(name, data)
    else:
        skipped.append("small.fa and the files made from it (they need abr.fa.gz)")
    if "aci.fa.gz" in made:
        x = bytearray(open(os.path.join(a.outdir, "aci.fa.gz"), "rb").read()[:30000000])
        for i in range(20000000, 20000400):
            x[i] ^= 0xFF
        write("corrupt3.fa.gz", bytes(x))
    else:
        skipped.append("corrupt3.fa.gz (needs aci.fa.gz)")

    # inputs for the plot cases, from the clade database in the repo
    repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    with tempfile.TemporaryDirectory() as tmp:
        os.makedirs(os.path.join(tmp, "xdg", "tidk"))
        shutil.copyfile(os.path.join(repo, "clades", "curated.csv"), os.path.join(tmp, "xdg", "tidk", "tidk_database.csv"))
        env = dict(os.environ, XDG_DATA_HOME=os.path.join(tmp, "xdg"))
        runs = [("search_small.tsv", ["search", "small.fa", "-s", "TTAGG", "-o", "x"], "x_telomeric_repeat_windows.tsv"),
                ("search_abr.tsv", ["search", "abr.fa.gz", "-s", "TTAGG", "-o", "y"], "y_telomeric_repeat_windows.tsv"),
                ("find_edge.tsv", ["find", "edge.fa", "-c", "Coleoptera", "-o", "z"], "z_telomeric_repeat_windows.tsv")]
        for name, args, result in runs:
            if args[1] not in made:
                skipped.append(f"{name} (needs {args[1]})")
                continue
            args[1] = os.path.join(a.outdir, args[1])
            r = subprocess.run([a.tidk] + args + ["-d", tmp], env=env, capture_output=True)
            if r.returncode != 0:
                sys.exit(f"{a.tidk} {' '.join(args)} failed:\n{r.stderr.decode(errors='replace')}")
            shutil.copyfile(os.path.join(tmp, result), os.path.join(a.outdir, name))
            made.append(name)

    print(f"{len(made)} files in {a.outdir}")
    for s in skipped:
        print(f"left out: {s}", file=sys.stderr)


if __name__ == "__main__":
    main()

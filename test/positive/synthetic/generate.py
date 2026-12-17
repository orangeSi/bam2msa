#!/usr/bin/env python3
"""Generate synthetic BAM + expected pairwise MSA cases.

The expected alignment is derived from each case's edit/CIGAR description in
this script, independently of bam2msa.
"""
import random
import re
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[2]
CASES = ROOT / "cases"
REF = ROOT / "ref.fa"
MANIFEST = ROOT / "manifest.tsv"

rng = random.Random(20261201)
REF1 = "".join(rng.choice("ACGT") for _ in range(200))
rng2 = random.Random(20261202)
REF2 = "".join(rng2.choice("ACGT") for _ in range(200))
rngL = random.Random(20261203)
REFL = "".join(rngL.choice("ACGT") for _ in range(10000))
REFS = {"chr1": REF1, "chr2": REF2, "chrL": REFL}


def parse_ops(ops):
    return ops


def build_read(ref_name, pos, ops, flag=0, name="r1"):
    ref = REFS[ref_name]
    rp = pos - 1
    q = []
    cigar = []
    for op in ops:
        kind = op[0]
        if kind in ("M", "="):
            n = op[1]
            bases = ref[rp:rp + n]
            rp += n
            q.append(bases)
            cigar.append(f"{n}{kind}")
        elif kind == "X":
            n = op[1]
            bases = op[2] if len(op) > 2 else ref[rp:rp + n]
            if len(bases) != n:
                raise ValueError("X bases length")
            rp += n
            q.append(bases)
            cigar.append(f"{n}{kind}")
        elif kind == "I":
            bases = op[1]
            q.append(bases)
            cigar.append(f"{len(bases)}I")
        elif kind == "S":
            bases = op[1]
            q.append(bases)
            cigar.append(f"{len(bases)}S")
        elif kind in ("D", "N"):
            n = op[1]
            rp += n
            cigar.append(f"{n}{kind}")
        elif kind == "H":
            n = op[1]
            cigar.append(f"{n}H")
        elif kind == "P":
            n = op[1]
            cigar.append(f"{n}P")
        else:
            raise ValueError(kind)
    return name, flag, ref_name, pos, "".join(cigar), "".join(q)


def project(ref_name, pos, cigar, seq, region_start, region_end, gap_char="-", boundary_char="-", softclip_char="-"):
    ref = REFS[ref_name]
    ops = [(int(n), op) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar)]
    first = 0
    while first < len(ops) and ops[first][1] == "H":
        first += 1
    leading_soft = first if first < len(ops) and ops[first][1] == "S" else -1
    head_soft = ops[first][0] if leading_soft >= 0 else 0
    last = len(ops) - 1
    while last >= 0 and ops[last][1] == "H":
        last -= 1
    trailing_soft = last if last >= 0 and ops[last][1] == "S" else -1
    tail_soft = ops[last][0] if trailing_soft >= 0 else 0

    rp = pos - 1
    qp = 0
    full_ref = []
    full_query = []
    for i, (n, op) in enumerate(ops):
        if i == leading_soft:
            qp += n
            continue
        if i == trailing_soft:
            continue
        if op in ("M", "=", "X"):
            full_ref.append(ref[rp:rp + n])
            full_query.append(seq[qp:qp + n])
            rp += n
            qp += n
        elif op in ("I", "S"):
            full_ref.append(gap_char * n)
            full_query.append(seq[qp:qp + n])
            qp += n
        elif op in ("D", "N"):
            full_ref.append(ref[rp:rp + n])
            full_query.append(gap_char * n)
            rp += n
        elif op in ("H", "P"):
            pass
        else:
            raise ValueError(op)
        if rp > region_end:
            break

    full_ref = "".join(full_ref)
    full_query = "".join(full_query)
    rcut = []
    qcut = []
    if pos > region_start:
        n = pos - region_start
        rcut.append(ref[region_start - 1:pos - 1])
        if head_soft > 0:
            soft = min(head_soft, n)
            qcut.append(boundary_char * (n - soft) + softclip_char * soft)
        else:
            qcut.append(boundary_char * n)
    ri = pos - 1
    for i, ch in enumerate(full_ref):
        if region_start - 1 <= ri <= region_end - 1:
            rcut.append(ch)
            qcut.append(full_query[i])
        if ch != gap_char:
            ri += 1
    if rp < region_end:
        n = region_end - rp
        rcut.append(ref[rp:region_end])
        if tail_soft > 0:
            soft = min(tail_soft, n)
            qcut.append(softclip_char * soft + boundary_char * (n - soft))
        else:
            qcut.append(boundary_char * n)
    return "".join(rcut), "".join(qcut)


def write_expected(rows, tsv, fa):
    with open(tsv, "w") as out:
        out.write("query_id\tAligned_Sequence\tReference_Sequence\n")
        for qid, q, r in rows:
            out.write(f"{qid}\t{q}\t{r}\n")
    with open(fa, "w") as out:
        for qid, q, r in rows:
            out.write(">ref\n" + r + "\n")
            out.write(">" + qid + "\n" + q + "\n")


def escape_vcf_info(value):
    return (str(value).replace("%", "%25").replace(";", "%3B").replace("=", "%3D")
            .replace(",", "%2C").replace(" ", "%20").replace("\t", "%09"))


def expected_variant_records(ref_name, pos, ops, flag, read_id, region_start, region_end):
    ref = REFS[ref_name]
    records = []
    strand = "-" if (flag & 16) else "+"
    ref_pos = pos - 1
    for op in ops:
        kind = op[0]
        if kind in ("M", "="):
            ref_pos += op[1]
        elif kind == "X":
            n = op[1]
            bases = op[2]
            for offset, base in enumerate(bases):
                ref_idx = ref_pos + offset
                if region_start - 1 <= ref_idx <= region_end - 1 and ref[ref_idx] != base:
                    records.append((ref_name, ref_idx + 1, ref[ref_idx], base, "SNP", read_id, strand))
            ref_pos += n
        elif kind == "I":
            inserted = op[1]
            if ref_pos > 0:
                anchor_pos = ref_pos
                if region_start <= anchor_pos <= region_end:
                    anchor = ref[ref_pos - 1]
                    records.append((ref_name, anchor_pos, anchor, anchor + inserted, "INS", read_id, strand))
            elif region_start == 1:
                anchor = ref[0]
                records.append((ref_name, 1, anchor, inserted + anchor, "INS", read_id, strand))
        elif kind == "D":
            n = op[1]
            del_start = ref_pos
            del_end = ref_pos + n - 1
            if del_start <= region_end - 1 and del_end >= region_start - 1:
                deleted = ref[ref_pos:ref_pos + n]
                if ref_pos > 0:
                    anchor = ref[ref_pos - 1]
                    records.append((ref_name, ref_pos, anchor + deleted, anchor, "DEL", read_id, strand))
                elif ref_pos + n < len(ref):
                    right = ref[ref_pos + n]
                    records.append((ref_name, 1, deleted + right, right, "DEL", read_id, strand))
            ref_pos += n
        elif kind == "N":
            ref_pos += op[1]
        elif kind in ("S", "H", "P"):
            pass
    return records


def write_expected_vcf(path, ref_name, read_specs, region_start, region_end, cigars):
    ref = REFS[ref_name]
    lines = [
        "##fileformat=VCFv4.2",
        "##source=bam2msa",
        f"##contig=<ID={ref_name},length={len(ref)}>",
        '##INFO=<ID=READ_ID,Number=1,Type=String,Description="Query read identifier">',
        '##INFO=<ID=EVENT,Number=1,Type=String,Description="Variant event type (SNP, INS, DEL)">',
        '##INFO=<ID=STRAND,Number=1,Type=String,Description="Read strand">',
        '##INFO=<ID=MAPQ,Number=1,Type=Integer,Description="Mapping quality">',
        '##INFO=<ID=CIGAR,Number=1,Type=String,Description="Read CIGAR">',
        '##FILTER=<ID=PASS,Description="All filters passed">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    ]
    for name, flag, rn, pos, ops in sorted(read_specs, key=lambda x: (x[3], x[0])):
        if rn != ref_name:
            continue
        cigar = cigars[name]
        for chrom, vpos, ref_base, alt_base, event, read_id, strand in expected_variant_records(rn, pos, ops, flag, name, region_start, region_end):
            info = f"READ_ID={escape_vcf_info(read_id)};EVENT={event};STRAND={strand};MAPQ=60;CIGAR={escape_vcf_info(cigar)}"
            lines.append("\t".join([chrom, str(vpos), ".", ref_base, alt_base, ".", "PASS", info]))
    Path(path).write_text("\n".join(lines) + "\n")


def add_case(case_id, reads, region=(1, 200), primary_only=1, small=1, note="", gap_char="-", boundary_char="-", softclip_char="-"):
    """reads: list of (ref_name, pos, ops, flag, name)."""
    d = CASES / case_id
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    sam = ["@HD\tVN:1.6\tSO:coordinate",
           "@SQ\tSN:chr1\tLN:200",
           "@SQ\tSN:chr2\tLN:200",
           "@SQ\tSN:chrL\tLN:10000"]
    built = []
    read_specs = []
    cigars = {}
    for ref_name, pos, ops, flag, name in reads:
        name, flag, ref_name, pos, cigar, seq = build_read(ref_name, pos, ops, flag, name)
        sam.append("\t".join(map(str, [name, flag, ref_name, pos, 60, cigar, "*", 0, 0, seq, "*"])))
        built.append((name, flag, ref_name, pos, cigar, seq))
        read_specs.append((name, flag, ref_name, pos, ops))
        cigars[name] = cigar
    (d / "sample.sam").write_text("\n".join(sam) + "\n")
    subprocess.run(["samtools", "sort", "-o", str(d / "sample.bam"), str(d / "sample.sam")], check=True)
    subprocess.run(["samtools", "index", str(d / "sample.bam")], check=True)

    if isinstance(region, tuple):
        if len(region) == 2:
            ref_name, rs0, re0 = built[0][2], region[0], region[1]
        else:
            ref_name, rs0, re0 = region[0], region[1], region[2]
    else:
        ref_name = region.split(":")[0]
        rs0, re0 = (int(x) for x in region.split(":")[1].split("-"))
    rs, re_ = (rs0, re0) if rs0 <= re0 else (re0, rs0)
    region_s = f"{ref_name}:{rs0}-{re0}"
    rows = []
    for name, flag, rn, pos, cigar, seq in built:
        if rn != ref_name:
            continue
        if flag & 4:
            continue
        if primary_only >= 1 and (flag & 2304) > 0:
            continue
        rr, qq = project(rn, pos, cigar, seq, rs, re_, gap_char, boundary_char, softclip_char)
        rows.append((name, qq, rr))
    write_expected(rows, d / "expected.tsv", d / "expected.fa")
    if read_specs:
        write_expected_vcf(d / "expected.vcf", read_specs[0][2], read_specs, rs, re_, cigars)
    rel = lambda p: str(p.relative_to(REPO))
    with open(MANIFEST, "a") as out:
        out.write("\t".join([case_id, "synthetic", "synthetic", rel(d / "sample.bam"), rel(REF), region_s,
                            str(primary_only), "0", gap_char, boundary_char, softclip_char, rel(d / "expected.tsv"), rel(d / "expected.fa"),
                            str(small), note]).rstrip() + "\n")


def main():
    if CASES.exists():
        shutil.rmtree(CASES)
    CASES.mkdir(parents=True)
    REF.write_text(">chr1\n" + REF1 + "\n>chr2\n" + REF2 + "\n>chrL\n" + REFL + "\n")
    MANIFEST.write_text("id\tsource\tmode\tbam\tref\tregion\tprimary_only\tspan_whole\tgap_char\tboundary_char\tsoftclip_char\texpected_tsv\texpected_fa\tsmall\tnote\n")

    one = lambda ops, pos=1, ref="chr1", flag=0: [(ref, pos, ops, flag, "r1")]
    add_case("exact_50M", one([("M", 50)]))
    add_case("exact_150M", one([("M", 150)]))
    add_case("equal_50", one([("=", 50)]))
    add_case("mismatch_X", one([("X", 50, "C" + REF1[1:50])]))
    add_case("insertion_inside", one([("M", 10), ("I", "GG"), ("M", 40)]))
    add_case("deletion_inside", one([("M", 10), ("D", 2), ("M", 40)]))
    add_case("N_inside", one([("M", 10), ("N", 2), ("M", 40)]))
    add_case("soft_left", one([("S", "GGGGG"), ("M", 50)]))
    add_case("soft_right", one([("M", 50), ("S", "TTTTT")]))
    add_case("hard_left", one([("H", 5), ("M", 50)]))
    add_case("hard_right", one([("M", 50), ("H", 5)]))
    add_case("pad_between", one([("M", 10), ("P", 1), ("M", 40)]))
    add_case("combo", one([("S", "GGGGG"), ("M", 10), ("I", "AA"), ("M", 10), ("X", 40, "C" + REF1[20:59]), ("M", 10), ("D", 2), ("M", 10), ("S", "TTTTT")]))
    add_case("insertion_left_boundary", one([("M", 30), ("I", "GG"), ("M", 50)], pos=1), region=(31, 80))
    add_case("insertion_right_boundary", one([("M", 80), ("I", "GG"), ("M", 20)], pos=1), region=(31, 80))
    add_case("deletion_cross_left", one([("M", 5), ("D", 2), ("M", 80)], pos=1), region=(31, 80))
    add_case("deletion_cross_right", one([("M", 75), ("D", 10), ("M", 25)], pos=1), region=(31, 80))
    add_case("partial_prefix", one([("M", 50)], pos=50))
    add_case("partial_suffix", one([("M", 50)], pos=100))
    add_case("partial_left", one([("M", 100)], pos=50), region=(51, 150))
    add_case("partial_right", one([("M", 100)], pos=100), region=(1, 100))
    add_case("one_base_overlap", one([("M", 30)], pos=50), region=(51, 150))
    add_case("reverse", one([("M", 50)], pos=10, flag=16))
    add_case("read1", one([("M", 50)], pos=10, flag=64))
    add_case("read2", one([("M", 50)], pos=10, flag=128))
    add_case("duplicate", one([("M", 50)], pos=10, flag=1024))
    add_case("qcfail", one([("M", 50)], pos=10, flag=512))
    add_case("secondary_all", one([("M", 50)], pos=10, flag=256), primary_only=0)
    add_case("supplementary_all", one([("M", 50)], pos=10, flag=2048), primary_only=0)
    add_case("multi_read", [
        ("chr1", 1, [("M", 50)], 0, "r1"),
        ("chr1", 20, [("M", 50), ("I", "A"), ("M", 20)], 0, "r2"),
        ("chr1", 30, [("D", 2), ("M", 80)], 0, "r3"),
    ])
    add_case("multi_ref", one([("M", 50)], pos=10, ref="chr2"), region=(1, 100))
    add_case("reversed_region", one([("M", 80)], pos=20), region=(100, 21), note="region normalized by bam2msa")
    add_case("long_1kb", one([("M", 1000)], pos=1, ref="chrL"), region=(1, 1000))
    add_case("long_10kb", one([("M", 10000)], pos=1, ref="chrL"), region=(1, 10000), small=0)
    add_case("insertion_long", one([("M", 100), ("I", "A" * 50), ("M", 100)]), region=(1, 200))
    add_case("deletion_long", one([("M", 100), ("D", 50), ("M", 100)], ref="chrL"), region=(1, 250))
    add_case("soft_both", one([("S", "GGG"), ("M", 100), ("S", "TTT")]))
    add_case("hard_and_soft", one([("H", 3), ("S", "GG"), ("M", 100), ("S", "TT"), ("H", 3)]))
    add_case("insertion_at_start", one([("I", "GG"), ("M", 50)]))
    add_case("deletion_at_start", one([("D", 2), ("M", 50)]))
    add_case("insertion_at_end", one([("M", 50), ("I", "GG")]))
    add_case("deletion_at_end", one([("M", 50), ("D", 2)]))
    add_case("region_inside_read", one([("M", 150)], pos=1), region=(50, 100))

    # Additional systematic small cases to reach the curated range.
    for i, n in enumerate([10, 20, 30, 40, 60, 70, 80, 90, 120, 140, 160, 180]):
        add_case(f"M_{n}", one([("M", n)]), small=0)
    for i, n in enumerate([2, 3, 5, 8, 12, 20]):
        add_case(f"I_{n}", one([("M", 20), ("I", "A" * n), ("M", 20)]), small=0)
    for i, n in enumerate([2, 3, 5, 8, 12, 20]):
        add_case(f"D_{n}", one([("M", 20), ("D", n), ("M", 20)]), small=0)
    for i, pos in enumerate([1, 2, 5, 10, 20, 50]):
        add_case(f"POS_{pos}", one([("M", 50)], pos=pos), small=0)
    for i, (start, end) in enumerate([(1, 50), (10, 60), (20, 80), (50, 150), (100, 200)]):
        add_case(f"REGION_{start}_{end}", one([("M", 100)], pos=1), region=(start, end), small=0)
    for i, n in enumerate([1, 2, 3, 5, 10]):
        add_case(f"INS_SLOT_{i}", one([("M", 10), ("I", "A" * n), ("M", 10)]), region=(1, 40), small=0)
    for i, n in enumerate([1, 2, 3, 5, 10]):
        add_case(f"DEL_SPAN_{i}", one([("M", 10), ("D", n), ("M", 10)]), region=(1, 40), small=0)

    # Systematic full-reference / local-region coverage grid.
    mismatch_base = next(b for b in "ACGT" if b != REF1[0])
    grid = [
        ("exact", [("M", 100)], 0, "chr1", 1, 1),
        ("equal", [("=", 100)], 0, "chr1", 1, 1),
        ("mismatch_X", [("X", 100, mismatch_base + REF1[1:100])], 0, "chr1", 1, 1),
        ("insertion", [("M", 50), ("I", "AAAAA"), ("M", 50)], 0, "chr1", 1, 1),
        ("deletion", [("M", 50), ("D", 5), ("M", 50)], 0, "chr1", 1, 1),
        ("skip_N", [("M", 50), ("N", 5), ("M", 50)], 0, "chr1", 1, 1),
        ("soft_left", [("S", "GGGGG"), ("M", 100)], 0, "chr1", 1, 1),
        ("soft_right", [("M", 100), ("S", "TTTTT")], 0, "chr1", 1, 1),
        ("soft_both", [("S", "GGG"), ("M", 100), ("S", "TTT")], 0, "chr1", 1, 1),
        ("hard_left", [("H", 5), ("M", 100)], 0, "chr1", 1, 1),
        ("hard_right", [("M", 100), ("H", 5)], 0, "chr1", 1, 1),
        ("hard_both", [("H", 3), ("M", 100), ("H", 3)], 0, "chr1", 1, 1),
        ("padding", [("M", 50), ("P", 2), ("M", 50)], 0, "chr1", 1, 1),
        ("insertion_at_start", [("I", "AAAAA"), ("M", 100)], 0, "chr1", 1, 1),
        ("insertion_at_end", [("M", 100), ("I", "AAAAA")], 0, "chr1", 1, 1),
        ("deletion_at_start", [("D", 5), ("M", 100)], 0, "chr1", 1, 1),
        ("deletion_at_end", [("M", 100), ("D", 5)], 0, "chr1", 1, 1),
        ("adjacent_indels", [("M", 20), ("I", "AAA"), ("D", 4), ("M", 20)], 0, "chr1", 1, 1),
        ("complex", [("S", "GGGGG"), ("M", 20), ("I", "AA"), ("M", 20), ("D", 3), ("M", 20), ("N", 2), ("M", 20), ("S", "TTTTT")], 0, "chr1", 1, 1),
        ("partial_prefix", [("M", 50)], 0, "chr1", 50, 1),
        ("partial_suffix", [("M", 50)], 0, "chr1", 1, 1),
        ("reverse", [("M", 100)], 16, "chr1", 1, 1),
        ("read1", [("M", 100)], 64, "chr1", 1, 1),
        ("read2", [("M", 100)], 128, "chr1", 1, 1),
        ("duplicate", [("M", 100)], 1024, "chr1", 1, 1),
        ("qcfail", [("M", 100)], 512, "chr1", 1, 1),
        ("secondary", [("M", 100)], 256, "chr1", 1, 0),
        ("supplementary", [("M", 100)], 2048, "chr1", 1, 0),
        ("long_insertion", [("M", 50), ("I", "A" * 20), ("M", 50)], 0, "chr1", 1, 1),
        ("long_deletion", [("M", 50), ("D", 20), ("M", 50)], 0, "chr1", 1, 1),
        ("boundary_ins_left", [("M", 30), ("I", "AAAAA"), ("M", 50)], 0, "chr1", 1, 1),
        ("boundary_ins_right", [("M", 80), ("I", "AAAAA"), ("M", 20)], 0, "chr1", 1, 1),
        ("boundary_del_left", [("M", 30), ("D", 5), ("M", 50)], 0, "chr1", 1, 1),
        ("boundary_del_right", [("M", 75), ("D", 10), ("M", 25)], 0, "chr1", 1, 1),
        ("long_read", [("M", 1000)], 0, "chrL", 1, 1),
        ("multi_ref", [("M", 100)], 0, "chr2", 1, 1),
    ]
    coverage = []
    for cat, ops, flag, ref, full_pos, primary in grid:
        if ref == "chrL":
            full_region = (1, 10000)
            inside_region = (1, 5000)
            span_region = (1001, 2000)
            inside_pos, span_pos = 100, 900
        else:
            full_region = (1, 200)
            inside_region = (1, 150)
            span_region = (31, 80)
            inside_pos, span_pos = 20, 1
        for angle, pos, region in [
            ("full", full_pos, full_region),
            ("local_inside", inside_pos, inside_region),
            ("local_span", span_pos, span_region),
        ]:
            cid = f"grid_{angle}_{cat}"
            add_case(cid, one(ops, pos=pos, ref=ref, flag=flag), region=region,
                     primary_only=primary, small=0, note=f"coverage grid: {cat} / {angle}")
            coverage.append((cat, angle, cid))

    # Multi-read cases in both angles.
    multi_reads = lambda base: [
        ("chr1", base, [("M", 50)], 0, "r1"),
        ("chr1", base + 19, [("M", 50), ("I", "A"), ("M", 20)], 0, "r2"),
        ("chr1", base + 29, [("D", 2), ("M", 80)], 0, "r3"),
    ]
    for angle, base, region in [
        ("full", 1, (1, 200)),
        ("local_inside", 20, (1, 150)),
        ("local_span", 1, (31, 80)),
    ]:
        cid = f"grid_{angle}_multi_read"
        add_case(cid, multi_reads(base), region=region, primary_only=1, small=0,
                 note=f"coverage grid: multi_read / {angle}")
        coverage.append(("multi_read", angle, cid))

    # Visible character cases: boundary vs internal deletion vs soft clip.
    char_specs = [
        ("chars_boundary_deletion", [("M", 10), ("D", 2), ("M", 10)]),
        ("chars_softclip", [("S", "GGGGG"), ("M", 50), ("S", "TTTTT")]),
        ("chars_combo", [("S", "GGG"), ("M", 10), ("I", "AA"), ("M", 10), ("D", 2), ("M", 10), ("S", "TTT")]),
    ]
    for name, ops in char_specs:
        for angle, region in [("full", (1, 200)), ("local_inside", (1, 150))]:
            add_case(f"{name}_{angle}", one(ops, pos=20), region=region,
                     gap_char="-", boundary_char="~", softclip_char="s", small=1,
                     note=f"visible boundary/softclip chars: {name} / {angle}")

    with open(ROOT / "coverage.tsv", "w") as out:
        out.write("category\tangle\tcase_id\n")
        for row in coverage:
            out.write("\t".join(row) + "\n")

    print(f"generated {sum(1 for _ in MANIFEST.read_text().splitlines()) - 1} synthetic cases")


if __name__ == "__main__":
    main()

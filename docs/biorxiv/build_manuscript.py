from pathlib import Path
from docx import Document
from docx.enum.section import WD_SECTION
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Inches, Pt, RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent / "bam2msa-biorxiv-v0.7.3.docx"

doc = Document()
section = doc.sections[0]
section.top_margin = Inches(1)
section.bottom_margin = Inches(1)
section.left_margin = Inches(1)
section.right_margin = Inches(1)

normal = doc.styles["Normal"]
normal.font.name = "Times New Roman"
normal.font.size = Pt(11)
normal.paragraph_format.space_after = Pt(6)
normal.paragraph_format.line_spacing = 1.15

for style_name in ["Heading 1", "Heading 2", "Title"]:
    style = doc.styles[style_name]
    style.font.name = "Times New Roman"
    style.font.color.rgb = RGBColor(0, 0, 0)

def heading(text, level=1):
    p = doc.add_heading(text, level=level)
    for run in p.runs:
        run.font.name = "Times New Roman"
        run.font.color.rgb = RGBColor(0, 0, 0)
    return p

def para(text="", bold_prefix=None, italic=False, size=11):
    p = doc.add_paragraph()
    if bold_prefix:
        r = p.add_run(bold_prefix)
        r.bold = True
        r.font.size = Pt(size)
    r = p.add_run(text)
    r.italic = italic
    r.font.size = Pt(size)
    return p

def bullet(text):
    p = doc.add_paragraph(text, style="List Bullet")
    p.paragraph_format.space_after = Pt(2)
    return p

def numbered_ref(text):
    p = doc.add_paragraph()
    p.paragraph_format.left_indent = Inches(0.3)
    p.paragraph_format.first_line_indent = Inches(-0.3)
    p.paragraph_format.space_after = Pt(4)
    p.add_run(text)
    return p

def shade_cell(cell, fill):
    tc_pr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:fill"), fill)
    tc_pr.append(shd)

def table(headers, rows, widths=None, font_size=9):
    t = doc.add_table(rows=1, cols=len(headers))
    t.style = "Table Grid"
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    hdr = t.rows[0].cells
    for i, text in enumerate(headers):
        hdr[i].text = ""
        p = hdr[i].paragraphs[0]
        r = p.add_run(text)
        r.bold = True
        r.font.size = Pt(font_size)
        shade_cell(hdr[i], "E8EEF7")
    for row in rows:
        cells = t.add_row().cells
        for i, text in enumerate(row):
            cells[i].text = ""
            p = cells[i].paragraphs[0]
            r = p.add_run(str(text))
            r.font.size = Pt(font_size)
    if widths:
        for row in t.rows:
            for i, width in enumerate(widths):
                row.cells[i].width = Inches(width)
    doc.add_paragraph()
    return t

title = doc.add_paragraph()
title.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = title.add_run("bam2msa: fast region-specific pairwise and reference-anchored multiple-sequence alignment from BAM/CRAM files")
r.bold = True
r.font.size = Pt(17)

p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
p.add_run("orangeSi").bold = True

p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = p.add_run("Independent Researcher, China")
r.italic = True

p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
p.add_run("Corresponding author: orangeSi (ilikeorangeapple@gmail.com)")

p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = p.add_run("Preprint prepared for bioRxiv • December 2026 • software version v0.7.3")
r.italic = True
r.font.size = Pt(9.5)

heading("Abstract", 1)
para(
    "Targeted sequencing and genome-editing assays often require inspection of read alignments "
    "over a small genomic interval, yet many alignment-to-MSA workflows construct or manipulate "
    "alignments for the full reference before extracting the region of interest. We present bam2msa, "
    "a Crystal command-line tool that reads an indexed BAM or CRAM file through samtools, projects "
    "reads directly onto a user-defined reference interval using their CIGAR strings, and emits either "
    "per-read pairwise alignments or a deterministic reference-anchored global multiple-sequence "
    "alignment (MSA). The global mode represents point mutations, internal deletions, and insertions, "
    "including insertions at the region boundary, by placing insertions at fixed reference-boundary "
    "slots and padding them to the maximum observed width. bam2msa supports multiple regions, "
    "BAM/CRAM/STDIN input, configurable gap characters, and reproducible positive checks. The "
    "implementation is validated against 292 positive cases derived from gofasta, SAMv1, real BWA, "
    "CRISPResso2, and synthetic CIGAR fixtures, including parity checks against gofasta. On a "
    "same-SAM core benchmark, bam2msa was approximately 18-fold faster than gofasta across "
    "1,000–20,000 reads, and 19–37-fold faster on the tested regions of a 500-read CRISPResso2 BAM. "
    "bam2msa is available at https://github.com/orangeSi/bam2msa under the v0.7.3 source tag, with "
    "static Linux and unsigned macOS binaries. It is a focused utility for targeted alignment "
    "inspection, not a replacement for sequence-aware MSA or clinical interpretation."
)
p = doc.add_paragraph()
p.add_run("Keywords: ").bold = True
p.add_run("BAM; CRAM; multiple-sequence alignment; targeted sequencing; CRISPR; indel analysis")

heading("Introduction", 1)
para(
    "BAM and CRAM files are standard containers for aligned sequencing reads [1,2]. In targeted "
    "sequencing, CRISPR amplicon assays, and validation experiments, users frequently need to inspect "
    "how individual reads align to a short reference interval, including substitutions, deletions, "
    "soft clips, and insertions. General-purpose MSA tools such as MAFFT [5] operate on extracted "
    "sequences and can align homologous insertions, but they do not directly consume a BAM region or "
    "retain reference coordinates. Conversely, genome browsers and alignment viewers are excellent for "
    "visual inspection but do not provide a compact, reproducible pairwise or global alignment table "
    "that can be consumed by scripts."
)
para(
    "gofasta provides pairwise read-versus-reference alignment from SAM input [7], and CRISPResso2 "
    "provides dedicated genome-editing analysis and allele tables [6]. These tools address important "
    "parts of the targeted-analysis workflow, but a lightweight component that starts from an indexed "
    "BAM/CRAM, operates only on a requested region, and can return both per-read rows and a global "
    "reference-anchored MSA remains useful for custom pipelines and quality-control review."
)
para(
    "bam2msa was designed around three constraints: (i) project reads directly onto the requested "
    "reference interval instead of constructing a full-reference alignment; (ii) preserve reference "
    "coordinates and read-level metadata; and (iii) make the global MSA deterministic so that the same "
    "input and parameters produce the same columns. The tool is implemented in Crystal and uses "
    "samtools for BAM/CRAM access. This paper describes its implementation, validation, and measured "
    "performance."
)

heading("Implementation", 1)
heading("Command-line workflow", 2)
para(
    "The input is a reference FASTA, an indexed BAM/CRAM (or SAM on standard input), and one or more "
    "1-based inclusive regions such as chr1:1000-1200. For a BAM/CRAM input, bam2msa invokes "
    "samtools view with the requested region, validates the BAM reference length against the FASTA, "
    "and then processes each SAM record. Read filters include primary-only mode and an optional "
    "whole-region requirement; the latter retains only reads whose reference alignment spans the "
    "complete interval. Soft clips do not count as reference span, whereas deletions and N skips do."
)
heading("Pairwise projection", 2)
para(
    "For every accepted record, the CIGAR string is parsed into reference- and query-consuming "
    "operations. Reference bases and query bases are constructed in a common coordinate system, and "
    "only the requested interval is cut out for output. The pairwise representation distinguishes "
    "three cases: internal deletion gaps, positions outside the read alignment, and terminal soft "
    "clips. The default TSV output contains the aligned query and reference strings, a consensus "
    "string, the region label, read identifier, pairing/strand/FLAG/POS/MAPQ/CIGAR fields, and "
    "read_start, read_end, softclip_left, and softclip_right metadata. An alternative two-row format "
    "emits a reference row followed by query rows. Optional coloring highlights mismatches and indels "
    "for terminal display."
)
heading("Reference-anchored global MSA", 2)
para(
    "The --msa option changes the output to aligned FASTA. The reference is the first record and "
    "defines the column skeleton. Each read contributes one character per reference base: a matching "
    "or substituted base is retained, an internal deletion becomes a gap, and positions outside the "
    "read alignment or within soft clips become gaps. Insertions are assigned to one of "
    "region_length + 1 insertion slots, one for each boundary between reference bases. The width of "
    "each slot is the maximum insertion length observed at that boundary across all accepted reads. "
    "Each read's insertion is left-aligned in its slot and right-padded with gaps. This policy is "
    "deterministic, keeps all rows equal in length, and handles insertions at the start, middle, end, "
    "and after the final reference base."
)
para(
    "Multiple regions are processed independently, each producing a separate FASTA block in command-line "
    "order. FASTA sequences are wrapped at 80 columns. Boundary and soft-clip characters are normalized "
    "to the configured gap character in MSA output. The implementation intentionally does not perform "
    "sequence-aware alignment of insertion sequences; that distinction is discussed below."
)
heading("Implementation and reproducibility", 2)
para(
    "bam2msa is implemented in Crystal 1.22.3 and uses a vendored command-line parser. Linux release "
    "binaries are statically linked so that they do not require a matching host glibc version; macOS "
    "binaries are dynamically linked and unsigned. samtools is an external runtime dependency and is "
    "not bundled. The repository includes the positive fixtures, expected outputs, and Makefile targets "
    "used in this paper. The current release is v0.7.3."
)

heading("Results", 1)
heading("Positive validation", 2)
para(
    "The positive suite contains 292 cases (62 in the small subset) spanning independent data sources "
    "and CIGAR behaviors (Table 1). Expected pairwise outputs were generated independently: gofasta "
    "and CRISPResso2 fixtures use gofasta v1.2.3, the SAMv1 example follows the specification, and "
    "synthetic cases are produced by the repository's fixture generator. The full suite passes with "
    "make positive, and the optional live parity check compares bam2msa's pairwise output with gofasta "
    "sam toPairAlign on a real BAM. MSA-specific CLI tests cover synthetic insertions, terminal "
    "insertions, multiple regions, and a CRISPResso2 BAM."
)
table(
    ["Source", "Cases (small)", "Role in validation"],
    [
        ["gofasta v1.2.3", "60 (6)", "Independent pairwise parity across 20 regions and three datasets"],
        ["Real BWA demo BAM", "20 (3)", "Realistic CIGARs, long deletions, soft clips, reverse reads"],
        ["SAMv1 canonical", "2 (2)", "Primary-only and all-alignment behavior"],
        ["CRISPResso2 BAM", "5 (3)", "Real BAM regions, including a 40 bp short region"],
        ["Synthetic", "205 (48)", "CIGAR grid, visible characters, indels, long reads"],
        ["Total", "292 (62)", "Full positive suite; make test runs the small subset"],
    ],
    widths=[1.3, 1.0, 4.0],
)
p = doc.add_paragraph()
r = p.add_run("Table 1. Positive datasets used for pairwise and MSA validation.")
r.italic = True
r.font.size = Pt(9)

heading("Performance", 2)
para(
    "Performance was measured on the same machine with the test harness in the repository. The "
    "same-SAM core benchmark feeds identical SAM records to bam2msa and gofasta and writes output to "
    "/dev/null; it uses a 10 kb reference and a 2 kb region. bam2msa was 17.7–18.7-fold faster across "
    "1,000–20,000 reads (Table 2). On a 500-read CRISPResso2 BAM, bam2msa was 19–37-fold faster for the "
    "tested full and amplicon regions; the total test-path comparison was approximately 25-fold in "
    "the repository benchmark. These values are workload-specific: bam2msa benefits from projecting "
    "only the requested interval, whereas gofasta constructs/trims a full-reference alignment."
)
table(
    ["Workload", "bam2msa", "gofasta", "Observed speedup"],
    [
        ["Same-SAM core, 1k–20k reads, 2 kb region", "0.022–0.412 s", "0.392–7.72 s", "17.7–18.7×"],
        ["CRISPResso2 BAM, 500 reads, tested regions", "0.005–0.010 s", "0.200–0.201 s", "19–37×"],
        ["CRISPResso2 BAM, total test path", "0.022 s", "0.801 s", "~36×"],
    ],
    widths=[2.3, 1.1, 1.1, 1.2],
)
p = doc.add_paragraph()
r = p.add_run("Table 2. Representative benchmark results. Times are environment-dependent and are not a universal performance claim.")
r.italic = True
r.font.size = Pt(9)

heading("Insertion-aware MSA example", 2)
para(
    "To illustrate the global MSA output, we used a committed three-read BAM and the region chr1:50-90. "
    "One read contains a one-base insertion after reference position 88, one read ends before the region "
    "end, and one read has a leading deletion at the region start. The resulting reference-first MSA "
    "contains a single insertion column, with all rows of equal length."
)
table(
    ["Record", "Aligned sequence"],
    [
        ["ref_chr1:50-90", "TACGAAGCGAGTATCGTCTCGACCATACTAAGGTTGCCC-AA"],
        ["r1", "TACGAAGCGAGTATCGTCTC----------------------"],
        ["r2", "TACGAAGCGAGTATCGTCTCGACCATACTAAGGTTGCCCAAA"],
        ["r3", "-ACGAAGCGAGTATCGTCTCGACCATACTAAGGTTGCCC-AA"],
    ],
    widths=[1.4, 4.9],
    font_size=8,
)
p = doc.add_paragraph()
r = p.add_run("Table 3. Reference-anchored MSA example with multiple reads and an insertion. All four rows have length 42.")
r.italic = True
r.font.size = Pt(9)

doc.add_picture(str(ROOT / "docs/biorxiv/figures/workflow.png"), width=Inches(6.2))
p = doc.add_paragraph()
r = p.add_run("Figure 1. bam2msa workflow. A BAM/CRAM input is restricted to the requested region through samtools, projected with CIGAR-aware logic, and emitted as pairwise TSV rows or as a reference-first global MSA in FASTA format.")
r.italic = True
r.font.size = Pt(9)

heading("Discussion", 1)
para(
    "bam2msa occupies a narrow but practical position in the targeted-sequencing toolbox. It is not "
    "intended to replace sequence-aware MSA methods such as MAFFT [5], which are appropriate when "
    "insertion sequences must be aligned to one another, or dedicated editing-analysis platforms such "
    "as CRISPResso2 [6]. Instead, it provides reproducible, reference-anchored views of the reads that "
    "overlap a requested interval, with a global mode that makes insertion positions explicit and "
    "consistent across reads."
)
para(
    "The deterministic insertion-slot policy has clear advantages: output does not depend on read "
    "order or on an external aligner, all rows are equal in length, and the reference coordinate system "
    "is retained. The trade-off is that different insertion sequences at the same boundary are placed "
    "in the same slot without internal sequence alignment. This is appropriate for inspection and for "
    "downstream analyses that expect a reference-anchored representation, but it should not be "
    "interpreted as a homology-aware MSA of inserted sequences."
)
para(
    "The current implementation has several limitations. It buffers accepted rows for one region in "
    "memory, so memory use scales with reads × region length. It does not provide a consensus row, "
    "allele-frequency table, sequence-aware insertion alignment, or native Windows release. Read "
    "conversion is currently sequential. These choices keep the tool small and predictable; extensions "
    "can be added without changing the existing pairwise output contract."
)
para(
    "Potential applications include rapid review of CRISPR amplicon alignments, targeted validation of "
    "indels, generation of compact reference-anchored MSAs for custom reports, and quality control of "
    "region-specific read projections. The positive suite and benchmark scripts are intended to make "
    "future changes auditable and to separate correctness claims from performance claims."
)

heading("Availability and requirements", 1)
para("Project name: bam2msa")
para("Source code: https://github.com/orangeSi/bam2msa")
para("Version: v0.7.3")
para("License: no separate license file is currently included in the repository; consult the repository before redistribution.")
para("Requirements: Crystal 1.22.3 for source builds; samtools in PATH for BAM/CRAM input; indexed BAM/CRAM for file input; make and Python 3 for tests.")
para("Binaries: static Linux x86_64/aarch64 archives and unsigned macOS x86_64/arm64 archives are produced by the release workflow. samtools is not bundled.")
para("Tests: make spec; make positive; make msa-test; make release-check.")
para("Data availability: all positive fixtures and expected outputs are included in the repository; no new primary data were generated.")

heading("Author contributions", 1)
para("orangeSi designed the software, implemented the code and tests, performed validation and benchmarking, and wrote the manuscript.")

heading("Competing interests", 1)
para("The author declares no competing interests.")

heading("Funding", 1)
para("No specific funding was received for this work.")

heading("Ethics", 1)
para("Not applicable. This work used public and synthetic test data and did not involve human participants or animals.")

heading("References", 1)
refs = [
    "1. Li H, Handsaker B, Wysoker A, Fennell T, Ruan J, Homer N, Marth G, Abecasis G, Durbin R; 1000 Genome Project Data Processing Subgroup. The Sequence Alignment/Map format and SAMtools. Bioinformatics. 2009;25(16):2078–2079.",
    "2. Danecek P, Bonfield JK, Liddle J, Marshall J, Ohan V, Pollard MO, Whitwham A, Keane T, McCarthy SA, Davies RM, Li H. Twelve years of SAMtools and BCFtools. GigaScience. 2021;10(2):giab008.",
    "3. Langmead B, Salzberg SL. Fast gapped-read alignment with Bowtie 2. Nature Methods. 2012;9:357–359.",
    "4. Li H, Durbin R. Fast and accurate short read alignment with Burrows–Wheeler transform. Bioinformatics. 2009;25(14):1754–1760.",
    "5. Katoh K, Standley DM. MAFFT multiple sequence alignment software version 7: improvements in performance and usability. Molecular Biology and Evolution. 2013;30(4):772–780.",
    "6. Clement K, Rees H, Canver MC, Gehrke JM, Farouni R, Hsu JY, Cole MA, Liu DR, Joung JK, Bauer DE, Pinello L. CRISPResso2 provides accurate and rapid genome editing sequence analysis. Nature Biotechnology. 2019;37:224–226.",
    "7. Jackson B. gofasta: a fast and simple tool for working with SARS-CoV-2 genomes. GitHub. https://github.com/benjamincjackson/gofasta (version 1.2.3).",
]
for ref in refs:
    numbered_ref(ref)

doc.core_properties.title = "bam2msa: fast region-specific pairwise and reference-anchored multiple-sequence alignment from BAM/CRAM files"
doc.core_properties.author = "orangeSi"
doc.core_properties.subject = "bioRxiv software preprint"
doc.save(OUT)
print(OUT)

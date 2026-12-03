# CRISPResso2 BAM fixture

- Upstream: `pinellolab/CRISPResso2` (`tests/Both.Cas9.fastq.smallGenome.bam`,
  `tests/smallGenome/smallGenome.fa`; see upstream `LICENSE.txt`)
- BAM: 500 reads, Bowtie2 alignment to `chr9` (2,160 bp) and `chr11` (2,300 bp)
- Regions: full chr9/chr11 plus the HEK3 and FANCF amplicons from
  `tests/Cas9.regions.txt`
- Expected pairalign MSAs: generated with gofasta v1.2.3 `sam toPairAlign`
  from the BAM-derived SAM; `N` padding normalized to `-`; only reads
  overlapping each region are retained.
- Purpose: real CRISPResso2 BAM integration test. It does not test
  CRISPResso2 allele-table alignment compatibility.

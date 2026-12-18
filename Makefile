CRYSTAL ?= crystal
CRYSTAL_FLAGS ?= --release
CRYSTAL_CACHE_DIR ?= /tmp/bam2msa-crystal-cache
BIN ?= bin/bam2msa
TUI_BIN ?= bin/bam2msa-tui
GOFASTA ?=

.PHONY: build tui-build spec test msa-test color-test vcf-test annotation-test highlight-test tui-test gofasta-cache-test vcf-gofasta-test annotation-gofasta-test gofasta-parity-test refresh-gofasta-cache positive release-check bench core-bench clean

build:
	mkdir -p $(dir $(BIN)) $(CRYSTAL_CACHE_DIR)
	cd src && CRYSTAL_CACHE_DIR=$(CRYSTAL_CACHE_DIR) $(CRYSTAL) build $(CRYSTAL_FLAGS) bam2msa.cr -o ../$(BIN)

tui-build:
	mkdir -p $(dir $(TUI_BIN)) $(CRYSTAL_CACHE_DIR)
	cd src && CRYSTAL_CACHE_DIR=$(CRYSTAL_CACHE_DIR) $(CRYSTAL) build $(CRYSTAL_FLAGS) bam2msa_tui.cr -o ../$(TUI_BIN)

spec:
	cd src && CRYSTAL_CACHE_DIR=$(CRYSTAL_CACHE_DIR) $(CRYSTAL) spec

test: build spec tui-build
	BAM2MSA=$(abspath $(BIN)) sh test/demo.sh
	BAM2MSA=$(abspath $(BIN)) sh test/regression.sh
	python3 test/positive/check_coverage.py
	BAM2MSA=$(abspath $(BIN)) POSITIVE_SMALL=1 sh test/positive/run.sh
	BAM2MSA=$(abspath $(BIN)) sh test/msa.sh
	BAM2MSA=$(abspath $(BIN)) sh test/colorize.sh
	BAM2MSA=$(abspath $(BIN)) sh test/vcf.sh
	BAM2MSA=$(abspath $(BIN)) sh test/annotation.sh
	BAM2MSA=$(abspath $(BIN)) sh test/highlight.sh
	python3 test/test_bam2msa_tui.py
	python3 test/test_gofasta_cache.py
	GOFASTA="$(GOFASTA)" BAM2MSA=$(abspath $(BIN)) python3 test/vcf_gofasta.py
	GOFASTA="$(GOFASTA)" BAM2MSA=$(abspath $(BIN)) sh test/gofasta_parity.sh
	GOFASTA="$(GOFASTA)" BAM2MSA=$(abspath $(BIN)) python3 test/annotation_gofasta.py

msa-test: build
	BAM2MSA=$(abspath $(BIN)) sh test/msa.sh

color-test: build
	BAM2MSA=$(abspath $(BIN)) sh test/colorize.sh

vcf-test: build
	BAM2MSA=$(abspath $(BIN)) sh test/vcf.sh

annotation-test: build
	BAM2MSA=$(abspath $(BIN)) sh test/annotation.sh

highlight-test: build
	BAM2MSA=$(abspath $(BIN)) sh test/highlight.sh

tui-test: build tui-build
	python3 test/test_bam2msa_tui.py
	cd src && CRYSTAL_CACHE_DIR=$(CRYSTAL_CACHE_DIR) $(CRYSTAL) spec spec/tui_parser_spec.cr
	BAM2MSA=$(abspath $(BIN)) python3 test/test_tui_main.py

gofasta-cache-test:
	python3 test/test_gofasta_cache.py

vcf-gofasta-test: build
	BAM2MSA=$(abspath $(BIN)) GOFASTA="$(GOFASTA)" python3 test/vcf_gofasta.py

annotation-gofasta-test: build
	BAM2MSA=$(abspath $(BIN)) GOFASTA="$(GOFASTA)" python3 test/annotation_gofasta.py

gofasta-parity-test: build
	BAM2MSA=$(abspath $(BIN)) GOFASTA="$(GOFASTA)" sh test/gofasta_parity.sh

refresh-gofasta-cache: build
	BAM2MSA=$(abspath $(BIN)) GOFASTA="$(if $(GOFASTA),$(GOFASTA),gofasta)" GOFASTA_CACHE_REFRESH=1 python3 test/vcf_gofasta.py
	BAM2MSA=$(abspath $(BIN)) GOFASTA="$(if $(GOFASTA),$(GOFASTA),gofasta)" GOFASTA_CACHE_REFRESH=1 sh test/gofasta_parity.sh
	BAM2MSA=$(abspath $(BIN)) GOFASTA="$(if $(GOFASTA),$(GOFASTA),gofasta)" GOFASTA_CACHE_REFRESH=1 python3 test/annotation_gofasta.py

positive: build
	python3 test/positive/check_coverage.py
	BAM2MSA=$(abspath $(BIN)) sh test/positive/run.sh

release-check: spec positive msa-test color-test vcf-test annotation-test highlight-test tui-test gofasta-cache-test
	BAM2MSA=$(abspath $(BIN)) python3 test/bench_positive.py --reps 3

bench: build
	BAM2MSA=$(abspath $(BIN)) sh test/bench.sh

core-bench: build
	BAM2MSA=$(abspath $(BIN)) GOFASTA="$${GOFASTA:-gofasta}" python3 test/bench_core.py

clean:
	rm -rf bin
	rm -rf $(CRYSTAL_CACHE_DIR)

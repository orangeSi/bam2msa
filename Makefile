CRYSTAL ?= crystal
CRYSTAL_FLAGS ?= --release
CRYSTAL_CACHE_DIR ?= /tmp/bam2msa-crystal-cache
BIN ?= bin/bam2msa
GOFASTA ?=

.PHONY: build spec test msa-test color-test vcf-test annotation-test vcf-gofasta-test annotation-gofasta-test positive release-check bench core-bench clean

build:
	mkdir -p $(dir $(BIN)) $(CRYSTAL_CACHE_DIR)
	cd src && CRYSTAL_CACHE_DIR=$(CRYSTAL_CACHE_DIR) $(CRYSTAL) build $(CRYSTAL_FLAGS) bam2msa.cr -o ../$(BIN)

spec:
	cd src && CRYSTAL_CACHE_DIR=$(CRYSTAL_CACHE_DIR) $(CRYSTAL) spec

test: build spec
	BAM2MSA=$(abspath $(BIN)) sh test/demo.sh
	BAM2MSA=$(abspath $(BIN)) sh test/regression.sh
	python3 test/positive/check_coverage.py
	BAM2MSA=$(abspath $(BIN)) POSITIVE_SMALL=1 sh test/positive/run.sh
	BAM2MSA=$(abspath $(BIN)) sh test/msa.sh
	BAM2MSA=$(abspath $(BIN)) sh test/colorize.sh
	BAM2MSA=$(abspath $(BIN)) sh test/vcf.sh
	BAM2MSA=$(abspath $(BIN)) sh test/annotation.sh
	@if [ -n "$(GOFASTA)" ] || command -v gofasta >/dev/null 2>&1; then \
		GOFASTA="$${GOFASTA:-$$(command -v gofasta)}" BAM2MSA=$(abspath $(BIN)) python3 test/vcf_gofasta.py; \
	else \
		echo "SKIP: gofasta VCF positive control not requested"; \
	fi
	@if [ -n "$(GOFASTA)" ] || command -v gofasta >/dev/null 2>&1; then \
		GOFASTA="$${GOFASTA:-$$(command -v gofasta)}" BAM2MSA=$(abspath $(BIN)) sh test/gofasta_parity.sh; \
	else \
		echo "SKIP: live gofasta parity not requested; vendored gofasta expected outputs are used by test/positive"; \
	fi
	@if [ -n "$(GOFASTA)" ] || command -v gofasta >/dev/null 2>&1; then \
		GOFASTA="$${GOFASTA:-$$(command -v gofasta)}" BAM2MSA=$(abspath $(BIN)) python3 test/annotation_gofasta.py; \
	else \
		echo "SKIP: gofasta annotation cross-check not requested"; \
	fi

msa-test: build
	BAM2MSA=$(abspath $(BIN)) sh test/msa.sh

color-test: build
	BAM2MSA=$(abspath $(BIN)) sh test/colorize.sh

vcf-test: build
	BAM2MSA=$(abspath $(BIN)) sh test/vcf.sh

annotation-test: build
	BAM2MSA=$(abspath $(BIN)) sh test/annotation.sh

vcf-gofasta-test: build
	BAM2MSA=$(abspath $(BIN)) GOFASTA="$(if $(GOFASTA),$(GOFASTA),gofasta)" python3 test/vcf_gofasta.py

annotation-gofasta-test: build
	BAM2MSA=$(abspath $(BIN)) GOFASTA="$(if $(GOFASTA),$(GOFASTA),gofasta)" python3 test/annotation_gofasta.py

positive: build
	python3 test/positive/check_coverage.py
	BAM2MSA=$(abspath $(BIN)) sh test/positive/run.sh

release-check: spec positive msa-test color-test vcf-test annotation-test
	BAM2MSA=$(abspath $(BIN)) python3 test/bench_positive.py --reps 3

bench: build
	BAM2MSA=$(abspath $(BIN)) sh test/bench.sh

core-bench: build
	BAM2MSA=$(abspath $(BIN)) GOFASTA="$${GOFASTA:-gofasta}" python3 test/bench_core.py

clean:
	rm -rf bin
	rm -rf $(CRYSTAL_CACHE_DIR)

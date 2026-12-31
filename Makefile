PYTHON ?= python3
MDTEXPDF ?= mdtexpdf
PAPER_PDF := tilted-semi-dirac-2d-lifshitz-finite-part-count.pdf

.PHONY: all check c99 figures pdf lean sums verify-sums clean

all: check c99 figures pdf

check: results/verify.txt

results/verify.txt: code/verify.py
	@mkdir -p results
	OMP_NUM_THREADS=1 $(PYTHON) -B $< > $@
	@tail -n 1 $@

c99:
	@mkdir -p results
	bash code/run_c99.sh > results/c99_local.txt
	@tail -n 1 results/c99_local.txt

figures:
	OMP_NUM_THREADS=1 $(PYTHON) -B code/make_figures.py

pdf: $(PAPER_PDF) intro/intro.pdf

$(PAPER_PDF): paper.md $(wildcard figures/*.png)
	$(MDTEXPDF) convert --read-metadata $< $@

intro/intro.pdf: intro/intro.md $(wildcard intro/figures/*.png)
	cd intro && $(MDTEXPDF) convert --read-metadata intro.md intro.pdf

lean:
	cd lean && lake exe cache get && lake build && lake env leanchecker --fresh TiltedSemiDirac && lake env lean AxiomsCheck.lean

sums:
	find paper.md $(PAPER_PDF) intro code figures release lean/TiltedSemiDirac lean/TiltedSemiDirac.lean lean/Challenge.lean lean/AxiomsCheck.lean lean/lakefile.lean lean/lean-toolchain lean/lake-manifest.json results -maxdepth 2 -type f ! -name SHA256SUMS ! -name '*.pyc' | LC_ALL=C sort | xargs sha256sum > results/SHA256SUMS

verify-sums:
	sha256sum -c --quiet results/SHA256SUMS

clean:
	rm -f $(PAPER_PDF) intro/intro.pdf

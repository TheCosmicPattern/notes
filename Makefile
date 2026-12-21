PYTHON   ?= python3
OCTAVE   ?= octave-cli
TECTONIC ?= tectonic
TEX_SRCS := $(wildcard tex/*.tex)
LETTER_SRCS := tex/D2_Carrier_Bias_Order_Note.tex \
              tex/E2_Bose_Fermi_QEC_Letter.tex \
              tex/E3_Cographic_Holonomy_SLAM_Letter.tex
PDF_OUTS := $(patsubst tex/%.tex,build/%.pdf,$(TEX_SRCS))
PUBLISHED_VERIFIERS := verify/boson_fermion_stabilizer_and_symplectic_pauli.py \
                       verify/coalescing_nodes_divided_differences.py \
                       verify/nonabelian_gauge_holonomy_and_cographic_faults.py \
                       verify/verify_two_sided_ladder.py

.PHONY: all verify pdf check-tex-sources check check-octave clean

all: verify

verify: pdf check check-octave
	@echo "PASS  TeX builds, Python verifiers and the Octave shrinkage test passed."

pdf: check-tex-sources $(PDF_OUTS)

check-tex-sources: $(LETTER_SRCS)

build/%.pdf: tex/%.tex
	@mkdir -p build
	$(TECTONIC) --outdir build $<

check: $(PUBLISHED_VERIFIERS)
	@set -e; \
	for s in verify/*.py; do \
	  echo "=== Running $$s ==="; \
	  case "$$s" in \
	    verify/boson_fermion_stabilizer_and_symplectic_pauli.py) \
	      $(PYTHON) -B "$$s" --check-steane-table tex/E2_Bose_Fermi_QEC_Letter.tex ;; \
	    *) $(PYTHON) -B "$$s" ;; \
	  esac; \
	done

check-octave:
	$(OCTAVE) --quiet --no-init-file --eval "addpath('notes'); test_nordic_rectangular_bbp_shrink();"

clean:
	rm -rf build

PYTHON   ?= python3
OCTAVE   ?= octave-cli
TECTONIC ?= tectonic
TEX_SRCS := $(wildcard tex/*.tex)
LETTER_SRCS := tex/D2_Carrier_Bias_Order_Note.tex \
              tex/E2_Bose_Fermi_QEC_Letter.tex \
              tex/E3_Cographic_Holonomy_SLAM_Letter.tex
PDF_OUTS := $(patsubst tex/%.tex,build/%.pdf,$(TEX_SRCS))

.PHONY: all verify pdf check-tex-sources check check-octave clean

all: verify

verify: pdf check check-octave
	@echo "PASS  TeX builds, Python verifiers and the Octave shrinkage test passed."

pdf: check-tex-sources $(PDF_OUTS)

check-tex-sources: $(LETTER_SRCS)

build/%.pdf: tex/%.tex
	@mkdir -p build
	SOURCE_DATE_EPOCH=0 $(TECTONIC) --untrusted --outdir build $<

check:
	$(PYTHON) -B tools/sync_shared_files.py --local
	$(PYTHON) -B -m doctest README.md
	@set -e; \
	for s in verify/*.py; do \
	  echo "=== Running $$s ==="; \
	  case "$$s" in \
	    verify/boson_fermion_stabilizer_and_symplectic_pauli.py) \
	      out=$$($(PYTHON) -B "$$s" --check-steane-table tex/E2_Bose_Fermi_QEC_Letter.tex) ;; \
	    *) out=$$($(PYTHON) -B "$$s") ;; \
	  esac; \
	  test -n "$$out" || { echo "No evidence from $$s" >&2; exit 1; }; \
	  printf '%s\n' "$$out"; \
	done

check-octave:
	$(OCTAVE) --quiet --no-init-file --eval "addpath('notes'); test_nordic_rectangular_bbp_shrink();"

clean:
	rm -rf build

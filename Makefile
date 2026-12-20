PYTHON   ?= python3
OCTAVE   ?= octave-cli
TECTONIC ?= tectonic
TEX_SRCS := $(wildcard tex/*.tex)
PDF_OUTS := $(patsubst tex/%.tex,build/%.pdf,$(TEX_SRCS))

.PHONY: all verify pdf check check-octave clean

all: verify

verify: pdf check check-octave
	@echo "PASS  TeX builds, Python verifiers and the Octave shrinkage test passed."

pdf: $(PDF_OUTS)

build/%.pdf: tex/%.tex
	@mkdir -p build
	$(TECTONIC) --outdir build $<

check:
	@set -e; \
	for s in verify/*.py; do \
	  echo "=== Running $$s ==="; \
	  $(PYTHON) -B "$$s"; \
	done

check-octave:
	$(OCTAVE) --quiet --no-init-file --eval "addpath('notes'); test_nordic_rectangular_bbp_shrink();"

clean:
	rm -rf build

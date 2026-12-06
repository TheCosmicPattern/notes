PYTHON   ?= python3
TECTONIC ?= tectonic
TEX_SRCS := $(wildcard tex/*.tex)
PDF_OUTS := $(patsubst tex/%.tex,build/%.pdf,$(TEX_SRCS))

.PHONY: all verify pdf check clean

all: verify

verify: pdf check
	@echo "PASS  all applied TeX builds and exact verifiers passed."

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

clean:
	rm -rf build

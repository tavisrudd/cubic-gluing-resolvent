export SOURCE_DATE_EPOCH = 1767225600
export FORCE_SOURCE_DATE = 1

# toolchain/ holds only the flake files, so Nix does not copy the paper into its store.
TEXSHELL ?= nix develop 'path:./toolchain\#manuscript' --command
LATEXMK ?= $(TEXSHELL) latexmk
LATEXMK_FLAGS ?= -xelatex -interaction=nonstopmode -halt-on-error
PYTHON ?= nix shell nixpkgs\#python3 -c python3
SOURCE := cubic_gluing_resolvent.tex
JOBNAME := cubic_gluing_resolvent

.PHONY: all check evidence manuscript warnings clean distclean

all: check

check: evidence manuscript warnings

evidence:
	nix-shell -p 'python3.withPackages (ps: [ ps.sympy ])' --run \
		'python3 verification/resolvent_identities.py --check verification/resolvent-identities.txt'
	nix-shell -p 'python3.withPackages (ps: [ ps.sympy ])' --run \
		'python3 verification/chordal_transversality.py --check verification/chordal-transversality.txt'
	$(PYTHON) verification/subgroup_check.py --check verification/subgroup-check.txt
	$(PYTHON) verification/degenerations.py --check verification/degenerations.txt
	cd verification && sha256sum --check SHA256SUMS

manuscript: $(SOURCE)
	$(LATEXMK) $(LATEXMK_FLAGS) -jobname=$(JOBNAME) $(SOURCE)

warnings: manuscript
	@if grep -En 'Overfull|Underfull|LaTeX Warning|Package .* Warning|undefined references|Citation .* undefined' $(JOBNAME).log; then \
		exit 1; \
	fi

clean:
	$(LATEXMK) -c -jobname=$(JOBNAME) $(SOURCE)

distclean:
	$(LATEXMK) -C -jobname=$(JOBNAME) $(SOURCE)

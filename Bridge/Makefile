PYTHON ?= python3
OLD ?= ../Kwon_EUV_v17_GitHub
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export MPLBACKEND=Agg
export PYTHONDONTWRITEBYTECODE=1
.PHONY: all check summary lp plots replay direct
all: summary lp plots check
summary:
	mkdir -p results figures
	$(PYTHON) src/bounds19.py
	$(PYTHON) src/summary19.py
	$(PYTHON) src/allowance19.py
lp:
	$(PYTHON) src/audit_lp.py
plots:
	$(PYTHON) src/visual19.py
check:
	$(PYTHON) -m unittest discover -s tests -v
direct:
	$(MAKE) -C $(OLD) native
	PYTHONPATH=$(OLD)/src $(PYTHON) src/direct19.py
replay: direct
	$(PYTHON) src/envelope19.py
	$(PYTHON) src/grid19.py
	$(MAKE) all

# Hybrid MPI + OpenMP 2-D heat diffusion.
#
#   make            build the four solvers and the helper tools
#   make verify     check every version against the sequential one (19 checks)
#   make demo       run all four versions on config/default.conf
#   make bench      timing sweeps, then tables and figures (takes a long time)
#   make analyse    rebuild tables and figures from the existing CSV
#
#   MACHINE         the name of this machine (default i5-13G)
#   RUN_DIR         folder for that machine's sweep (default results/$(MACHINE)/).
#                   Each folder gets timings.csv, machine.txt, analysis.md and figures.
#   make report     build the PDF report from report/report.typ
#   make clean      remove bin/ and out/ (never touches results/ or figures/)
#   make distclean  also remove the measured results and figures

CC      := gcc
MACHINE ?= i5-13G
RUN_DIR ?= results/$(MACHINE)
MPICC   := $(shell command -v mpicc 2>/dev/null)
CFLAGS  := -O2 -Wall -Wextra -std=gnu11 -march=native
OMPFLAG := -fopenmp
LDLIBS  := -lm
SRC     := src/config.c src/grid.c src/output.c src/timing.c
BIN     := bin

ALL := $(BIN)/heat_seq $(BIN)/heat_omp $(BIN)/compare
ifneq ($(MPICC),)
ALL += $(BIN)/heat_mpi $(BIN)/heat_hybrid
else
$(info mpicc not found: building the sequential, OpenMP and compare programs only.)
$(info Install MPI with:  sudo apt install -y libopenmpi-dev openmpi-bin)
endif

.PHONY: all verify demo bench analyse report clean distclean

all: $(ALL)

$(BIN):
	@mkdir -p $(BIN)

$(BIN)/heat_seq: src/heat_seq.c $(SRC) src/heat.h | $(BIN)
	$(CC) $(CFLAGS) -o $@ src/heat_seq.c $(SRC) $(LDLIBS)

$(BIN)/heat_omp: src/heat_omp.c $(SRC) src/heat.h | $(BIN)
	$(CC) $(CFLAGS) $(OMPFLAG) -o $@ src/heat_omp.c $(SRC) $(LDLIBS)

$(BIN)/heat_mpi: src/heat_mpi.c $(SRC) src/heat.h src/decomp.h | $(BIN)
	$(MPICC) $(CFLAGS) -o $@ src/heat_mpi.c $(SRC) $(LDLIBS)

$(BIN)/heat_hybrid: src/heat_hybrid.c $(SRC) src/heat.h src/decomp.h | $(BIN)
	$(MPICC) $(CFLAGS) $(OMPFLAG) -o $@ src/heat_hybrid.c $(SRC) $(LDLIBS)

$(BIN)/compare: tools/compare.c | $(BIN)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

verify: all
	@bash scripts/verify.sh

demo: all
	@mkdir -p out
	@echo "--- sequential";   ./$(BIN)/heat_seq --config config/default.conf
	@echo "--- OpenMP, 8 threads"; OMP_NUM_THREADS=8 ./$(BIN)/heat_omp --config config/default.conf
	@echo "--- MPI, 4 processes";  mpirun -np 4 ./$(BIN)/heat_mpi --config config/default.conf
	@echo "--- hybrid, 2 processes x 4 threads"; OMP_NUM_THREADS=4 mpirun -np 2 ./$(BIN)/heat_hybrid --config config/default.conf

bench: all
	@RUN_DIR=$(RUN_DIR) bash scripts/bench.sh
	@python3 tools/analyse.py $(RUN_DIR)/timings.csv $(RUN_DIR)

analyse:
	@python3 tools/analyse.py $(RUN_DIR)/timings.csv $(RUN_DIR)

report: report/PDC-Project-Report.pdf

report/PDC-Project-Report.pdf: report/report.typ $(wildcard figures/plots/*.png) $(wildcard results/afa-probook/*.png)
	typst compile --root . report/report.typ report/PDC-Project-Report.pdf

# clean removes only build products and scratch output.
clean:
	rm -rf $(BIN) out

# distclean also removes the measured data and its figures. Ctrl-C now to abort.
distclean: clean
	@echo "This deletes the measured timings, tables and plots."
	@sleep 3
	rm -f results/timings.csv results/analysis.md results/scaling.log figures/plots/*.png

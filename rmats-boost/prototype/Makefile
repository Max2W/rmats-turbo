# make RMATS=/path/to/built/rmats-turbo   (its L-BFGS-B and, for --solver legacy, its likelihood code are linked)
CXX ?= g++
FC := $(if $(filter default undefined,$(origin FC)),gfortran,$(FC))
CC := $(if $(filter default undefined,$(origin CC)),gcc,$(CC))
# other CPU, e.g. 64-bit ARM: make CXX=aarch64-linux-gnu-g++ CC=aarch64-linux-gnu-gcc FC=aarch64-linux-gnu-gfortran FLAGS=-O3 SSE=
SSE ?= -msse2
FLAGS ?= -O3 -march=native
DEFS = -DR_SCRIPTS=\"$(abspath $(RMATS))/rMATS_R\"
L = $(RMATS)/rMATS_C
HDR = $(wildcard src/*.hpp)
rmx: src/main.cpp $(HDR) legacy.o
	$(CXX) -std=c++17 $(FLAGS) $(DEFS) -Wall -Wno-misleading-indentation -fopenmp -o $@ src/main.cpp legacy.o lb1.o lb2.o lb3.o shim.o util.o -ldeflate -lgsl -lgslcblas -llapack -lblas -lgfortran -lm
legacy.o:
	$(FC) -c -O2 -o lb1.o $(L)/lbfgs_scipy/lbfgsb.f && $(FC) -c -O2 -o lb2.o $(L)/lbfgs_scipy/linpack.f && $(FC) -c -O2 -o lb3.o $(L)/lbfgs_scipy/timer.f
	$(CC) -c -O2 $(SSE) -funroll-loops -w -U_FORTIFY_SOURCE -D_FORTIFY_SOURCE=0 -Dprintf=quiet_printf -I$(L) -o legacy.o $(L)/src/myfunc.c && $(CC) -c -O2 $(SSE) -funroll-loops -fopenmp -w -I$(L) -o util.o $(L)/src/util.c && $(CC) -c -O2 -I$(L) -o shim.o src/legacy_shim.c
clean:
	rm -f rmx *.o

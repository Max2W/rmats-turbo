# make RMATS=/path/to/built/rmats-turbo   (its L-BFGS-B and, for --solver legacy, its likelihood code are linked)
CXX ?= g++
FLAGS ?= -O3 -march=native
L = $(RMATS)/rMATS_C
HDR = $(wildcard src/*.hpp)
rmx: src/main.cpp $(HDR) legacy.o
	$(CXX) -std=c++17 $(FLAGS) -Wall -Wno-misleading-indentation -fopenmp -o $@ src/main.cpp legacy.o lb1.o lb2.o lb3.o shim.o util.o -ldeflate -lgsl -lgslcblas -llapack -lblas -lgfortran -lm
legacy.o:
	gfortran -c -O2 -o lb1.o $(L)/lbfgs_scipy/lbfgsb.f && gfortran -c -O2 -o lb2.o $(L)/lbfgs_scipy/linpack.f && gfortran -c -O2 -o lb3.o $(L)/lbfgs_scipy/timer.f
	gcc -c -O2 -msse2 -funroll-loops -w -U_FORTIFY_SOURCE -D_FORTIFY_SOURCE=0 -Dprintf=quiet_printf -I$(L) -o legacy.o $(L)/src/myfunc.c && gcc -c -O2 -msse2 -funroll-loops -fopenmp -w -I$(L) -o util.o $(L)/src/util.c && gcc -c -O2 -I$(L) -o shim.o src/legacy_shim.c
clean:
	rm -f rmx *.o

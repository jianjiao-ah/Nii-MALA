# =============================================================================
# MPI Langevin + Gaussian mixture sampler (Enzyme gradient)
# =============================================================================

# MPI C compiler and final C++ linker
CC    := mpicc
CXX   := mpic++
SHELL := /bin/bash
.SHELLFLAGS := -o pipefail -c

# Enzyme works on LLVM IR. These defaults use the local LLVM 19 and Enzyme
# installation; they can still be overridden on the make command line.
ENZYME_CLANG  ?= /usr/bin/clang++-19
ENZYME_OPT    ?= /usr/bin/opt-19
ENZYME_PLUGIN ?= /home/jiao/software/Enzyme/build-llvm19/Enzyme/LLVMEnzyme-19.so

# Compiler and linker options
CFLAGS = -Wall #-Werror
CFLAGS += -Wextra
CFLAGS += -O2    #-O3

CXXFLAGS = $(CFLAGS)
CXXFLAGS += -std=c++17
LDFLAGS  := -lm

# C source files
C_SRCS := \
    main.c        \
    mpi_init.c    \
    mpi_batch.c   \
    mpi_stack.c   \
    mpi_flow.c    \
    data_loader.c \
    alloc.c       \
    rand_func.c   \
    readin.c      \
    user_prior.c

C_OBJS := $(C_SRCS:.c=.o)
CPP_OBJ := user_logll_grad.o
OBJS := $(C_OBJS) $(CPP_OBJ)

# Final executable
TARGET := a.out

# Default target
all: $(TARGET)

# Link with the MPI C++ wrapper. Enzyme has already generated ordinary machine
# code at this point, so no Enzyme runtime library is needed.
$(TARGET): $(OBJS)
	$(CXX) $(OBJS) $(LDFLAGS) -o $@

# C file build rule
%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

# Pass LLVM IR through memory; no .ll files are written to the project.
user_logll_grad.o: user_logll_grad.cpp | check-enzyme
	@echo "Enzyme: $< -> $@"
	@$(ENZYME_CLANG) $(CXXFLAGS) -S -emit-llvm $< -o - | \
		$(ENZYME_OPT) -load-pass-plugin=$(ENZYME_PLUGIN) \
			-passes='preserve-nvvm,enzyme' -S -o - 2> $@.log | \
		$(ENZYME_CLANG) $(CXXFLAGS) -x ir -c - -o $@ || { \
		status=$$?; cat $@.log; rm -f $@ $@.log; exit $$status; \
	}
	@rm -f $@.log

check-enzyme:
	@test -x "$(ENZYME_CLANG)" || { \
		echo "Clang++ not found: $(ENZYME_CLANG)" >&2; exit 2; \
	}
	@test -x "$(ENZYME_OPT)" || { \
		echo "LLVM opt not found: $(ENZYME_OPT)" >&2; exit 2; \
	}
	@test -f "$(ENZYME_PLUGIN)" || { \
		echo "Enzyme plugin not found: $(ENZYME_PLUGIN)" >&2; exit 2; \
	}

# Clean
clean:
	rm -f $(OBJS) $(TARGET) core *~ \
		user_logll_grad.ll user_logll_grad.enzyme.ll \
		user_logll_grad.enzyme.ll.log user_logll_grad.o.log

.PHONY: all clean check-enzyme

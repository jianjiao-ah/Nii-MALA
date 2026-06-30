# =============================================================================
# MPI Langevin + Gaussian mixture sampler Makefile
# =============================================================================

# Compilers
CC    := mpicc
CXX   := mpic++

# Compiler options
CFLAGS   := -Wall -Wextra -O2 -I/usr/include/adolc
CXXFLAGS := -Wall -Wextra -O2 -I/usr/include/adolc

# Linker options
LDFLAGS  := -lm -ladolc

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

# C++ source files
CPP_SRCS := \
    user_logll_grad.cpp

# Object files
C_OBJS   := $(C_SRCS:.c=.o)
CPP_OBJS := $(CPP_SRCS:.cpp=.o)
OBJS     := $(C_OBJS) $(CPP_OBJS)

# Final executable
TARGET := a.out

# Default target
all: $(TARGET)

# Link
$(TARGET): $(OBJS)
	$(CXX) $(OBJS) $(LDFLAGS) -o $@

# C file build rule
%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

# C++ file build rule
%.o: %.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

# Clean
clean:
	rm -f $(OBJS) $(TARGET) test.dat

.PHONY: all clean


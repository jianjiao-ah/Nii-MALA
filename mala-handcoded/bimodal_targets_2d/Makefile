# =============================================================================
# MPI MALA sampler Makefile - pure C version (no ADOL-C dependency)
# =============================================================================

# Compilers
CC  := mpicc

# Compiler options
CFLAGS  := -Wall -Wextra -O2

# Linker options
LDFLAGS := -lm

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
    user_prior.c  \
    user_logll_grad.c

# Object files
C_OBJS := $(C_SRCS:.c=.o)
OBJS   := $(C_OBJS)

# Final executable
TARGET := a.out

# Default target
all: $(TARGET)

# Link
$(TARGET): $(OBJS)
	$(CC) $(OBJS) $(LDFLAGS) -o $@

# C file build rule
%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

# Clean
clean:
	rm -f $(OBJS) $(TARGET)

.PHONY: all clean


# =============================================================================
# MPI MALA sampling Makefile -- pure C
# =============================================================================

# Compiler
CC := mpicc

# Compile options
CFLAGS := -Wall -Wextra -O3

# Link options
LDFLAGS := -lm

# C sources. main.c is the only executable entry point.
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

C_OBJS := $(C_SRCS:.c=.o)
OBJS := $(C_OBJS)

TARGET := a.out

all: $(TARGET)
mtmc: $(TARGET)

$(TARGET): $(OBJS)
	$(CC) $(OBJS) $(LDFLAGS) -o $@

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

clean:
	rm -f $(OBJS) $(TARGET) a_single.out *.single.o test.dat

.PHONY: all mtmc clean

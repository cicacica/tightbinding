# author : Cica
# wildcards: find files matched pattern, 
# after, replace .c to .o, we need list for objects 
CSOURCES := ${wildcard *.c}
COBJECTS := ${patsubst %.c,%.o,${CSOURCES}}   
FLAGS     = -g -Wall -O -cpp
LIBS      = -llapack -lblas -pg 
CC        = 
NAME      = tbcal
# the rule that doesn't make target
.PHONY: clean 

#parameter
K = 50

# check compiler
ICC_PRESENT = $(shell which icc > /dev/null; echo $$?)
GCC_PRESENT = $(shell which gcc > /dev/null; echo $$?)
ifeq (${GCC_PRESENT},0) 
CC = gcc
else ifeq (${ICC_PRESENT},0)
CC = icc
else 
$(error Please provide gcc or icc)
endif

# std flag
ifeq (${CC},gcc)
FLAGS += -std=gnu99
else
FLAGS += -std=c99
endif

%.o : %.c
	${CC} -o $@ $< ${FLAGS} ${LIBS} -c

all : ${COBJECTS}
	${CC} -o ${NAME} $^ ${LIBS} -lm && ./tbcal 1 ${K} && ./tbcal 2 ${K} && ./tbcal 3 ${K} &&  ./plot1.plt && evince p100.ps

clean : ${COBJECTS}
	rm $^	

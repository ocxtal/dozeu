
CC=gcc
OFLAGS=-O3
CFLAGS=$(OFLAGS) -std=c99 -Wall -Wno-unused-variable -Wno-unused-function -march=native -g
TESTS=test.ascii test.2bit test.protein

all: example example.2bit example.protein

example: example.c dozeu.h
	$(CC) $(CFLAGS) -o example example.c
example.2bit: example.2bit.c dozeu.h
	$(CC) $(CFLAGS) -o example.2bit example.2bit.c
example.protein: example.protein.c dozeu.h
	$(CC) $(CFLAGS) -o example.protein example.protein.c

test.ascii: test.dozeu.c dozeu.h
	$(CC) $(CFLAGS) -o test.ascii test.dozeu.c
test.2bit: test.dozeu.c dozeu.h
	$(CC) $(CFLAGS) -DDZ_NUCL_2BIT -o test.2bit test.dozeu.c
test.protein: test.dozeu.c dozeu.h
	$(CC) $(CFLAGS) -DDZ_PROTEIN -DDZ_MAT_SIZE=32 -o test.protein test.dozeu.c

test: all $(TESTS)
	./test.ascii
	./test.2bit
	./test.protein
	./example
	./example.2bit
	./example.protein

clean:
	rm -f example example.2bit example.protein $(TESTS)

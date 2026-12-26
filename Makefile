CC = gcc
OFLAGS = -O3
CFLAGS = $(OFLAGS) -std=c99 -Wall -Wextra -Wshadow -Wconversion -Wsign-conversion -Wno-type-limits -Wno-unused-variable -Wno-unused-function -march=native -g
CPPFLAGS = -I.
BUILD = build

FLAGS.ascii =
FLAGS.2bit = -DDZ_NUCL_2BIT
FLAGS.protein = -DDZ_PROTEIN -DDZ_MAT_SIZE=32
FLAGS.exact = -DDZ_EXACT_BLAST
FLAGS.sym = -DDZ_SYMMETRIC_XDROP

ALPHABETS = ascii 2bit protein
EXAMPLES = $(ALPHABETS:%=$(BUILD)/example.%)
TESTS = $(foreach a,$(ALPHABETS),$(BUILD)/test.$(a) $(BUILD)/test.$(a).exact $(BUILD)/test.$(a).sym)

all: $(EXAMPLES)

$(BUILD)/example.%: examples/%.c | $(BUILD)
	$(CC) $(CPPFLAGS) $(CFLAGS) -MMD -MP -MT $@ -MF $@.d -o $@ $<

$(BUILD)/test.%: tests/test.c | $(BUILD)
	$(CC) $(CPPFLAGS) $(foreach w,$(subst ., ,$*),$(FLAGS.$(w))) $(CFLAGS) -MMD -MP -MT $@ -MF $@.d -o $@ $<

$(BUILD):
	mkdir -p $@

test: $(TESTS) $(EXAMPLES)
	@for t in $^; do echo $$t; ./$$t || exit 1; done

clean:
	rm -rf $(BUILD)

.PHONY: all test clean

-include $(wildcard $(BUILD)/*.d)

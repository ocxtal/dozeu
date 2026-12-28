CC = gcc
CXX = g++
OFLAGS = -O3 -DNDEBUG
COMMON_FLAGS = $(OFLAGS) -Wall -Wextra -Wshadow -Wconversion -Wsign-conversion -Wno-type-limits -Wno-unused-variable -Wno-unused-function -march=native -g
CFLAGS = -std=c99 $(COMMON_FLAGS)
CXXFLAGS = -std=c++11 $(COMMON_FLAGS)
CPPFLAGS = -I.
BUILD = build

FLAGS.ascii =
FLAGS.2bit = -DDZ_NUCL_2BIT
FLAGS.protein = -DDZ_PROTEIN -DDZ_MAT_SIZE=32
FLAGS.exact = -DDZ_EXACT_BLAST
FLAGS.sym = -DDZ_SYMMETRIC_XDROP
FLAGS.bonus = -DDZ_FULL_LENGTH_BONUS
FLAGS.nmis = -DDZ_N_AS_UNMATCHING_BASE

ALPHABETS = ascii 2bit protein
EXAMPLES = $(ALPHABETS:%=$(BUILD)/example.%)
TESTS = $(foreach a,$(ALPHABETS:%=test.%) $(ALPHABETS:%=test_cc.%) test.ascii.nmis test.2bit.nmis,$(BUILD)/$(a) $(BUILD)/$(a).exact $(BUILD)/$(a).sym) $(BUILD)/test_qual_adj $(BUILD)/test_mat_size $(BUILD)/test_cmp_max
BONUS_TESTS = $(patsubst %,%.bonus,$(filter $(BUILD)/test.%,$(TESTS)) $(BUILD)/test_cc.ascii $(BUILD)/test_cc.protein)

all: $(EXAMPLES)

$(BUILD)/example.%: examples/%.c | $(BUILD)
	$(CC) $(CPPFLAGS) $(CFLAGS) -MMD -MP -MT $@ -MF $@.d -o $@ $<

$(BUILD)/test.%: tests/test.c | $(BUILD)
	$(CC) $(CPPFLAGS) $(foreach w,$(subst ., ,$*),$(FLAGS.$(w))) $(CFLAGS) -MMD -MP -MT $@ -MF $@.d -o $@ $<

$(BUILD)/test_cc.%: tests/test.cc | $(BUILD)
	$(CXX) $(CPPFLAGS) $(foreach w,$(subst ., ,$*),$(FLAGS.$(w))) $(CXXFLAGS) -MMD -MP -MT $@ -MF $@.d -o $@ $<

$(BUILD)/test_%: tests/%.c | $(BUILD)
	$(CC) $(CPPFLAGS) $(CFLAGS) -MMD -MP -MT $@ -MF $@.d -o $@ $<

$(BUILD):
	mkdir -p $@

test: $(TESTS) $(BONUS_TESTS) $(EXAMPLES)
	@for t in $^; do echo $$t; $$t || exit 1; done

clean:
	rm -rf $(BUILD)

.PHONY: all test clean

# make remakes included files, and test.% would overwrite test.*.d with a binary
$(wildcard $(BUILD)/*.d): ;
-include $(wildcard $(BUILD)/*.d)

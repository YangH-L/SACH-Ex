CXX       ?= g++
CXXFLAGS  ?= -std=c++17 -O3 -march=native -Wall -Wno-sign-compare
DYNFLAGS  ?= -std=c++17 -O3 -march=native -Wno-sign-compare -Wno-unused-variable -Wno-unused-but-set-variable -Wno-unused-result
TESTFLAGS  = -std=c++17 -O2 -g -Wall -Wno-sign-compare
HDRS       = $(wildcard src/*.h)

DYN_DIR    = third_party/DynamicICS
DYN_SRCS   = $(DYN_DIR)/gadget/gadget.cc $(DYN_DIR)/gadget/heap.cc $(DYN_DIR)/gadget/Tools.cc \
             $(DYN_DIR)/gadget/treap.cc $(DYN_DIR)/gadget/treap2.cc $(DYN_DIR)/core/glist.cc \
             $(DYN_DIR)/Index/Index.cc $(DYN_DIR)/Index/ICPIndex.cc $(DYN_DIR)/Index/OrdIndex.cc \
             $(DYN_DIR)/Dynamic/Dynamic.cc $(DYN_DIR)/Dynamic/ICPDynamic.cc $(DYN_DIR)/Dynamic/OrdDynamic.cc
DYN_OBJS   = $(DYN_SRCS:.cc=.o)
DYN_LIB    = $(DYN_DIR)/libdynics.a

BINS       = bin/sach_exp bin/gen_synth bin/convert_hinjava tests/test_main
ifneq ($(wildcard $(DYN_DIR)/CMakeLists.txt),)
BINS      += bin/bench_dynics
endif

all: $(BINS)

bin/sach_exp: tools/sach_exp.cpp $(HDRS)
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $<

bin/gen_synth: tools/gen_synth.cpp $(HDRS)
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $<

bin/convert_hinjava: tools/convert_hinjava.cpp $(HDRS)
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $<

$(DYN_DIR)/%.o: $(DYN_DIR)/%.cc
	$(CXX) $(DYNFLAGS) -c -o $@ $<

$(DYN_LIB): $(DYN_OBJS)
	ar rcs $@ $(DYN_OBJS)

bin/bench_dynics: tools/bench_dynics.cpp $(HDRS) $(DYN_LIB)
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -Wno-unused-variable -Wno-unused-result -o $@ tools/bench_dynics.cpp $(DYN_LIB)

tests/test_main: tests/test_main.cpp $(HDRS)
	$(CXX) $(TESTFLAGS) -o $@ $<

test: tests/test_main
	./tests/test_main 100 4

clean:
	rm -f bin/sach_exp bin/gen_synth bin/convert_hinjava bin/bench_dynics tests/test_main $(DYN_OBJS) $(DYN_LIB)

.PHONY: all test clean

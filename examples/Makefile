# Standalone example build against the Sayram2D static library.
#
# Build the library first from the repository root:
#
#   make -C .. install
#
# Then build the examples here:
#
#   make
#   make albert_young
#   make examples

CXX ?= c++
EIGEN_INCLUDE ?= /Users/xtao/local/include
HDF5_INCLUDE ?= /opt/homebrew/opt/hdf5/include
HDF5_LIBDIR ?= /opt/homebrew/opt/hdf5/lib
HDF5_LIBS ?= -lhdf5

SAYRAM2D ?= ../local
BUILD_DIR ?= build
LIB := $(SAYRAM2D)/lib/libsayram2d.a

CPPFLAGS := -I$(SAYRAM2D)/include -I$(EIGEN_INCLUDE)
APP_CPPFLAGS := -Iapp -Ialbert_young -I$(HDF5_INCLUDE)
CXXFLAGS ?= -std=c++20 -O2 -Wall -Wextra -DEIGEN_NO_DEBUG
HDF5_LDFLAGS := -L$(HDF5_LIBDIR)

ALBERT_YOUNG_BIN := $(BUILD_DIR)/albert_young_app
EXAMPLE1_BIN := $(BUILD_DIR)/example1
EXAMPLE1_ROW_BIN := $(BUILD_DIR)/example1_row
EXAMPLE1_COL_BIN := $(BUILD_DIR)/example1_col
EXAMPLE2_BIN := $(BUILD_DIR)/example2

ALBERT_YOUNG_SRCS := albert_young/main.cc app/config.cc app/io.cc \
                     albert_young/albert_young.cc
ALBERT_YOUNG_OBJS := $(patsubst %.cc,$(BUILD_DIR)/obj/%.o,$(ALBERT_YOUNG_SRCS))
EXAMPLE_BINS := $(EXAMPLE1_BIN) $(EXAMPLE1_ROW_BIN) \
                $(EXAMPLE1_COL_BIN) $(EXAMPLE2_BIN)

.PHONY: all albert_young examples example1 example1_row example1_col \
        example2 clean

all: albert_young examples

$(LIB):
	@echo "error: $(LIB) not found"
	@echo "build and install it from the library root with: make -C .. install"
	@exit 1

albert_young: $(ALBERT_YOUNG_BIN)
$(ALBERT_YOUNG_BIN): $(ALBERT_YOUNG_OBJS) $(LIB)
	$(CXX) $(CXXFLAGS) $^ $(HDF5_LDFLAGS) $(HDF5_LIBS) -o $@

examples: $(EXAMPLE_BINS)

$(EXAMPLE1_BIN): $(BUILD_DIR)/obj/example1.o $(LIB)
	$(CXX) $(CXXFLAGS) $^ -o $@
example1: $(EXAMPLE1_BIN)

$(EXAMPLE1_ROW_BIN): $(BUILD_DIR)/obj/example1_row.o $(LIB)
	$(CXX) $(CXXFLAGS) $^ -o $@
example1_row: $(EXAMPLE1_ROW_BIN)

$(EXAMPLE1_COL_BIN): $(BUILD_DIR)/obj/example1_col.o $(LIB)
	$(CXX) $(CXXFLAGS) $^ -o $@
example1_col: $(EXAMPLE1_COL_BIN)

$(EXAMPLE2_BIN): $(BUILD_DIR)/obj/example2.o $(LIB)
	$(CXX) $(CXXFLAGS) $^ -o $@
example2: $(EXAMPLE2_BIN)

$(BUILD_DIR)/obj/%.o: %.cc
	@mkdir -p $(dir $@)
	$(CXX) $(APP_CPPFLAGS) $(CPPFLAGS) $(CXXFLAGS) -c $< -o $@

clean:
	rm -rf $(BUILD_DIR)

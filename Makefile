# Sayram2D library, application, and examples.
#
#   make              build local/lib/libsayram2d.a
#   make albert_young  build examples/albert_young_app
#   make lib          build local/lib/libsayram2d.a
#   make examples     build the example executables without running them
#   make example1     build and run the time-independent paper problem
#   make example1_row build and run Example 1 with row-major storage
#   make example1_col build and run Example 1 with column-major storage
#   make example2     build and run the time-dependent example
#   make install      install headers and libsayram2d.a
#   make clean        remove temporary Make build files
#   make distclean    remove the library, app, and temporary files

CXX ?= c++
AR ?= ar

PREFIX ?= ./local
EIGEN_INCLUDE ?= /Users/xtao/local/include
HDF5_INCLUDE ?= /opt/homebrew/opt/hdf5/include
HDF5_LIBDIR ?= /opt/homebrew/opt/hdf5/lib
HDF5_LIBS ?= -lhdf5

CPPFLAGS := -Iinclude -I$(EIGEN_INCLUDE)
APP_CPPFLAGS := -Iexamples/app -Iexamples/albert_young -I$(HDF5_INCLUDE)
CXXFLAGS ?= -std=c++20 -O2 -DEIGEN_NO_DEBUG -Wall -Wextra
HDF5_LDFLAGS := -L$(HDF5_LIBDIR)

BUILD_DIR ?= build/sayram2d
EXAMPLE_BUILD_DIR ?= build/examples
LIB := $(PREFIX)/lib/libsayram2d.a
ALBERT_YOUNG_BIN := examples/albert_young_app
EXAMPLE1_BIN := examples/example1
EXAMPLE1_ROW_BIN := examples/example1_row
EXAMPLE1_COL_BIN := examples/example1_col
EXAMPLE2_BIN := examples/example2

CORE_SRCS := src/ini.cc src/mesh2d.cc src/boundary_conditions.cc src/solver.cc
ALBERT_YOUNG_SRCS := examples/albert_young/main.cc \
                    examples/app/config.cc examples/app/io.cc \
                    examples/albert_young/albert_young.cc
ALBERT_YOUNG_OBJS := $(patsubst examples/%.cc,$(EXAMPLE_BUILD_DIR)/obj/%.o,$(ALBERT_YOUNG_SRCS))
LIB_HEADERS := $(wildcard include/*.h) $(wildcard include/solver2d/*.h)
EXAMPLE_HEADERS := $(wildcard examples/app/*.h) \
                   $(wildcard examples/albert_young/*.h)
OBJS := $(patsubst src/%.cc,$(BUILD_DIR)/%.o,$(CORE_SRCS))
EXAMPLE_BINS := $(ALBERT_YOUNG_BIN) $(EXAMPLE1_BIN) $(EXAMPLE1_ROW_BIN) \
                $(EXAMPLE1_COL_BIN) $(EXAMPLE2_BIN)

.PHONY: all albert_young lib install examples example1 example1_row \
        example1_col example2 clean distclean

all: $(LIB)

# Every example links the installed-style static library.
$(ALBERT_YOUNG_BIN): $(ALBERT_YOUNG_OBJS) $(LIB)
	$(CXX) $(CXXFLAGS) $^ $(HDF5_LDFLAGS) $(HDF5_LIBS) -o $@

albert_young: $(ALBERT_YOUNG_BIN)

$(LIB): $(OBJS) Makefile
	@mkdir -p $(dir $@)
	@rm -f $@.tmp
	$(AR) rcs $@.tmp $(OBJS)
	@mv $@.tmp $@

$(BUILD_DIR)/%.o: src/%.cc $(LIB_HEADERS)
	@mkdir -p $(dir $@)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c $< -o $@

$(EXAMPLE_BUILD_DIR)/obj/%.o: examples/%.cc $(LIB_HEADERS) $(EXAMPLE_HEADERS)
	@mkdir -p $(dir $@)
	$(CXX) $(APP_CPPFLAGS) $(CPPFLAGS) $(CXXFLAGS) -c $< -o $@

lib: $(LIB)

examples: $(EXAMPLE_BINS)

$(EXAMPLE1_BIN): $(EXAMPLE_BUILD_DIR)/obj/example1.o $(LIB)
	$(CXX) $(CXXFLAGS) $^ -o $@

example1: $(EXAMPLE1_BIN)
	$(EXAMPLE1_BIN)

$(EXAMPLE1_ROW_BIN): $(EXAMPLE_BUILD_DIR)/obj/example1_row.o $(LIB)
	$(CXX) $(CXXFLAGS) $^ -o $@

example1_row: $(EXAMPLE1_ROW_BIN)
	$(EXAMPLE1_ROW_BIN)

$(EXAMPLE1_COL_BIN): $(EXAMPLE_BUILD_DIR)/obj/example1_col.o $(LIB)
	$(CXX) $(CXXFLAGS) $^ -o $@

example1_col: $(EXAMPLE1_COL_BIN)
	$(EXAMPLE1_COL_BIN)

$(EXAMPLE2_BIN): $(EXAMPLE_BUILD_DIR)/obj/example2.o $(LIB)
	$(CXX) $(CXXFLAGS) $^ -o $@

example2: $(EXAMPLE2_BIN)
	$(EXAMPLE2_BIN)

install: $(LIB)
	@mkdir -p "$(PREFIX)/include/solver2d" "$(PREFIX)/lib"
	cp include/*.h "$(PREFIX)/include/"
	cp include/solver2d/*.h "$(PREFIX)/include/solver2d/"

clean:
	rm -rf $(BUILD_DIR) $(EXAMPLE_BUILD_DIR) $(EXAMPLE_BINS)

distclean: clean
	rm -f $(LIB) $(ALBERT_YOUNG_BIN)

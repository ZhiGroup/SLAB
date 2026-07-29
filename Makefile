# Compiler and flags
CXX := g++
CC := gcc
CXXFLAGS := -std=c++17 -O3 -march=native -ffast-math -funroll-loops -flto
CFLAGS := -std=c11 -O3 -march=native -ffast-math -funroll-loops
CXXFLAGS += -Wall -Wextra -Wpedantic -Wno-unknown-pragmas
LDFLAGS := -flto -pthread

# OpenMP flags (for SLAB)
OPENMP_FLAGS := -fopenmp

# Directories
SRC_DIR := src
BUILD_DIR := build
BIN_DIR := bin
ROARING_DIR := $(SRC_DIR)/roaring

# Source files
SLAB_SOURCES := $(SRC_DIR)/SLAB.cpp $(SRC_DIR)/main.cpp
ROARING_SOURCES := $(ROARING_DIR)/roaring.c
CPBWT_SOURCES := $(SRC_DIR)/cPBWT.cpp

# Object files
SLAB_OBJECTS := $(SLAB_SOURCES:$(SRC_DIR)/%.cpp=$(BUILD_DIR)/%.o)
ROARING_OBJECTS := $(ROARING_SOURCES:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
CPBWT_OBJECTS := $(CPBWT_SOURCES:$(SRC_DIR)/%.cpp=$(BUILD_DIR)/%.o)

# Executables
SLAB_TARGET := $(BIN_DIR)/SLAB
CPBWT_TARGET := $(BIN_DIR)/cPBWT

# Include paths
INCLUDES := -I$(SRC_DIR) -I$(ROARING_DIR)

# Default target
all: directories $(SLAB_TARGET) $(CPBWT_TARGET)

# Create necessary directories
directories:
	@mkdir -p $(BUILD_DIR) $(BIN_DIR) $(BUILD_DIR)/roaring

# SLAB executable (with OpenMP and Roaring Bitmaps)
$(SLAB_TARGET): $(SLAB_OBJECTS) $(ROARING_OBJECTS)
	$(CXX) $(CXXFLAGS) $(OPENMP_FLAGS) $(INCLUDES) -o $@ $^ $(LDFLAGS) $(OPENMP_FLAGS)

# cPBWT executable
$(CPBWT_TARGET): $(CPBWT_OBJECTS)
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDFLAGS)

# Compile C++ objects for SLAB
$(BUILD_DIR)/%.o: $(SRC_DIR)/%.cpp | directories
	$(CXX) $(CXXFLAGS) $(OPENMP_FLAGS) $(INCLUDES) -c -o $@ $<

# Compile Roaring C objects
$(BUILD_DIR)/%.o: $(SRC_DIR)/%.c | directories
	$(CC) $(CFLAGS) $(INCLUDES) -c -o $@ $<

# Compile cPBWT objects
$(BUILD_DIR)/%.o: $(SRC_DIR)/%.cpp | directories
	$(CXX) $(CXXFLAGS) $(INCLUDES) -c -o $@ $<

# Clean build
clean:
	rm -rf $(BUILD_DIR) $(BIN_DIR)

# Install (optional - copy to /usr/local/bin)
install: all
	cp $(SLAB_TARGET) $(CPBWT_TARGET) /usr/local/bin/

# Debug build
debug: CXXFLAGS := -std=c++17 -g -O0 -Wall -Wextra -Wpedantic
debug: CFLAGS := -std=c11 -g -O0 -Wall -Wextra -Wpedantic
debug: all

# Release build (maximum optimization)
release: CXXFLAGS := -std=c++17 -O3 -march=native -ffast-math -funroll-loops -flto -DNDEBUG
release: CFLAGS := -std=c11 -O3 -march=native -ffast-math -funroll-loops -DNDEBUG
release: all

# Profile build
profile: CXXFLAGS := -std=c++17 -O3 -march=native -pg -fno-omit-frame-pointer
profile: CFLAGS := -std=c11 -O3 -march=native -pg -fno-omit-frame-pointer
profile: LDFLAGS := -pg
profile: all

# Help target
help:
	@echo "Available targets:"
	@echo "  all      - Build both SLAB and cPBWT (default)"
	@echo "  release  - Build with maximum optimizations"
	@echo "  debug    - Build with debug symbols"
	@echo "  profile  - Build for profiling"
	@echo "  clean    - Remove all build artifacts"
	@echo "  install  - Install to /usr/local/bin"
	@echo "  help     - Show this help message"

.PHONY: all clean install debug release profile help directories

# Individual targets for convenience
slab: directories $(SLAB_TARGET)
cpbwt: directories $(CPBWT_TARGET)

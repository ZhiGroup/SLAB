# Compiler and flags
CXX := g++
CC  := gcc
CXXFLAGS := -std=c++17 -O3 -march=native -ffast-math -funroll-loops -flto -fopenmp
CFLAGS   := -std=c11   -O3 -march=native -ffast-math -funroll-loops
CXXFLAGS += -Wall -Wextra -Wpedantic -Wno-unknown-pragmas
LDFLAGS  := -flto -pthread -fopenmp

# Directories
SRC_DIR     := src
BUILD_DIR   := build
BIN_DIR     := bin
ROARING_DIR := $(SRC_DIR)/roaring

# Source files
SLAB_SOURCES    := $(SRC_DIR)/SLAB.cpp $(SRC_DIR)/main.cpp
ROARING_SOURCES := $(ROARING_DIR)/roaring.c
CPBWT_SOURCES   := $(SRC_DIR)/cPBWT.cpp

# Object files
SLAB_OBJECTS    := $(SLAB_SOURCES:$(SRC_DIR)/%.cpp=$(BUILD_DIR)/%.o)
ROARING_OBJECTS := $(ROARING_SOURCES:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
CPBWT_OBJECTS   := $(CPBWT_SOURCES:$(SRC_DIR)/%.cpp=$(BUILD_DIR)/%.o)

# Executables
SLAB_TARGET  := $(BIN_DIR)/SLAB
CPBWT_TARGET := $(BIN_DIR)/cPBWT

# Include paths
INCLUDES := -I$(SRC_DIR) -I$(ROARING_DIR)

all: directories $(SLAB_TARGET) $(CPBWT_TARGET)

directories:
	@mkdir -p $(BUILD_DIR) $(BIN_DIR) $(BUILD_DIR)/roaring

# SLAB executable (OpenMP + Roaring)
$(SLAB_TARGET): $(SLAB_OBJECTS) $(ROARING_OBJECTS)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -o $@ $^ $(LDFLAGS)

# cPBWT executable
$(CPBWT_TARGET): $(CPBWT_OBJECTS)
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDFLAGS)

# One pattern rule for all C++ sources — now carries -fopenmp
$(BUILD_DIR)/%.o: $(SRC_DIR)/%.cpp | directories
	$(CXX) $(CXXFLAGS) $(INCLUDES) -c -o $@ $<

# Roaring C objects
$(BUILD_DIR)/%.o: $(SRC_DIR)/%.c | directories
	$(CC) $(CFLAGS) $(INCLUDES) -c -o $@ $<

clean:
	rm -rf $(BUILD_DIR) $(BIN_DIR)

install: all
	cp $(SLAB_TARGET) $(CPBWT_TARGET) /usr/local/bin/

debug: CXXFLAGS := -std=c++17 -g -O0 -Wall -Wextra -Wpedantic -fopenmp
debug: CFLAGS   := -std=c11   -g -O0 -Wall -Wextra -Wpedantic
debug: LDFLAGS  := -pthread -fopenmp
debug: all

release: all

profile: CXXFLAGS := -std=c++17 -O3 -march=native -pg -fno-omit-frame-pointer -fopenmp
profile: CFLAGS   := -std=c11   -O3 -march=native -pg -fno-omit-frame-pointer
profile: LDFLAGS  := -pg -pthread -fopenmp
profile: all

help:
	@echo "Targets: all (default), debug, release, profile, clean, install"

.PHONY: all clean install debug release profile help directories

slab:  directories $(SLAB_TARGET)
cpbwt: directories $(CPBWT_TARGET)

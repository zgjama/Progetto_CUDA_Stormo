CXX      := g++
CXXFLAGS := -O3 -std=c++17 -Wall -Wextra

TARGET_CPU := bin/stormi_cpu
SRC_CPU    := src/cpu/stormi_cpu.cpp

.PHONY: all cpu clean

all: cpu

cpu: $(TARGET_CPU)

$(TARGET_CPU): $(SRC_CPU)
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) $(SRC_CPU) -o $(TARGET_CPU) -lm

clean:
	rm -rf bin

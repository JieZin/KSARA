BUILD_DIR ?= build
GUROBI_HOME ?= /opt/gurobi1302/linux64

.PHONY: all configure build clean

all: build

configure:
	cmake -S . -B $(BUILD_DIR) -DCMAKE_BUILD_TYPE=Release -DGUROBI_HOME=$(GUROBI_HOME)

build: configure
	cmake --build $(BUILD_DIR) -j

clean:
	cmake -E rm -rf $(BUILD_DIR)

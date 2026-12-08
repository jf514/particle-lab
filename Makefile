# Bare clang -> wasm32. No emscripten: the solver is freestanding C++, so clang + wasm-ld is enough.
CXX ?= clang++
WASM_CXX ?= clang++

WASM_FLAGS = --target=wasm32 -std=c++17 -O3 -ffreestanding -fno-builtin -nostdlib \
             -fno-exceptions -fno-rtti -Wall -Wextra \
             -Wl,--no-entry -Wl,--strip-all -Wl,--export-memory

NATIVE_FLAGS = -std=c++17 -O2 -Wall -Wextra

SRC = src/solver.cpp
HDR = src/solver.h

.PHONY: all wasm test serve clean

all: wasm

wasm: web/solver.wasm

web/solver.wasm: $(SRC) src/wasm_api.cpp $(HDR)
	$(WASM_CXX) $(WASM_FLAGS) -o $@ $(SRC) src/wasm_api.cpp

build/headless: tests/headless.cpp $(SRC) $(HDR)
	@mkdir -p build
	$(CXX) $(NATIVE_FLAGS) -o $@ tests/headless.cpp $(SRC) -lm

test: build/headless
	./build/headless

serve: wasm
	python3 -m http.server -d web 8000

clean:
	rm -rf build web/solver.wasm

# Thin wrapper over the CMake presets so the common tasks are one word.
.PHONY: build release test bench plots quantlib chain sanitize format clean

build:
	cmake --preset release
	cmake --build --preset release --parallel

release: build

test: build
	ctest --preset release

bench: build
	./build/release/optio_bench

plots: build
	python3 tools/plot.py

quantlib: build
	./build/release/optio_tests -ts=quantlib

chain: build
	./build/release/optio chain tests/data/synthetic_chain.csv --spot 100 --rate 0.04 --div 0.01

sanitize:
	cmake --preset debug
	cmake --build --preset debug --parallel
	ctest --preset debug

format:
	git ls-files '*.cpp' '*.hpp' | xargs clang-format -i

clean:
	rm -rf build

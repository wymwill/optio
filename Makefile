# Thin wrapper over the CMake presets so the common tasks are one word.
.PHONY: build release test bench plots quantlib sanitize format clean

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

sanitize:
	cmake --preset debug
	cmake --build --preset debug --parallel
	ctest --preset debug

format:
	git ls-files '*.cpp' '*.hpp' | xargs clang-format -i

clean:
	rm -rf build

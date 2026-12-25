CXX ?= g++
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra -Wpedantic

.PHONY: test example clean
test: build/test_fv
	./build/test_fv
example: build/skin_zone
	./build/skin_zone
build/test_fv: tests/test_fv.cpp include/fv.hpp
	@mkdir -p build
	$(CXX) $(CXXFLAGS) $< -o $@
build/skin_zone: examples/skin_zone.cpp include/fv.hpp
	@mkdir -p build
	$(CXX) $(CXXFLAGS) $< -o $@
clean:
	rm -rf build

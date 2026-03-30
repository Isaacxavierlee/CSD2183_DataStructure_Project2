CXX = g++
CXXFLAGS = -std=c++17 -Wall -Wextra -O3 -march=native -flto -DNDEBUG
LDFLAGS = -flto

# For debugging (uncomment for development)
# CXXFLAGS = -std=c++17 -Wall -Wextra -g -O0

TARGET = simplify
SRCDIR = src
INCDIR = include
BUILDDIR = build

SOURCES = $(wildcard $(SRCDIR)/*.cpp)
OBJECTS = $(patsubst $(SRCDIR)/%.cpp, $(BUILDDIR)/%.o, $(SOURCES))

.PHONY: all clean test

all: $(TARGET)

$(TARGET): $(OBJECTS)
	$(CXX) $(LDFLAGS) -o $@ $^

$(BUILDDIR)/%.o: $(SRCDIR)/%.cpp | $(BUILDDIR)
	$(CXX) $(CXXFLAGS) -I$(INCDIR) -c $< -o $@

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

clean:
	rm -rf $(BUILDDIR) $(TARGET)

test: $(TARGET)
	@echo "Running smoke tests..."
	@sh tests/run_smoke_test.sh

# Performance test with different sizes
perf: $(TARGET)
	@echo "Running performance benchmarks..."
	@for size in 100 1000 10000 100000; do \
		echo "Testing with $$size vertices..."; \
		/usr/bin/time -f "Time: %e seconds, Memory: %M KB" ./$(TARGET) tests/data/test_$$size.csv $$((size/2)); \
	done
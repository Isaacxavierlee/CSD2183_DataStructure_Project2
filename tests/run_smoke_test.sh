#!/bin/bash

# Enhanced smoke test with performance tracking

GREEN='\033[0;32m'
RED='\033[0;31m'
YELLOW='\033[1;33m'
NC='\033[0m'

echo "========================================="
echo "APSC Polygon Simplification - Smoke Tests"
echo "========================================="

# Test 1: Basic example
echo -e "\n${YELLOW}Test 1: Basic example (target 12)${NC}"
./simplify tests/data/example_input.csv 12 > output_test1.txt 2> test1_metrics.txt
if [ $? -eq 0 ]; then
    echo -e "${GREEN}Test 1 passed${NC}"
else
    echo -e "${RED}Test 1 failed${NC}"
fi

# Test 2: No simplification needed
echo -e "\n${YELLOW}Test 2: Target larger than input${NC}"
./simplify tests/data/example_input.csv 100 > output_test2.txt 2> test2_metrics.txt
if [ $? -eq 0 ]; then
    echo -e "${GREEN}Test 2 passed${NC}"
else
    echo -e "${RED}Test 2 failed${NC}"
fi

# Test 3: Aggressive simplification
echo -e "\n${YELLOW}Test 3: Aggressive simplification (target 4)${NC}"
./simplify tests/data/example_input.csv 4 > output_test3.txt 2> test3_metrics.txt
if [ $? -eq 0 ]; then
    echo -e "${GREEN}Test 3 passed${NC}"
else
    echo -e "${RED}Test 3 failed${NC}"
fi

# Test 4: With lookahead disabled
echo -e "\n${YELLOW}Test 4: Lookahead disabled${NC}"
APSC_LOOKAHEAD=0 ./simplify tests/data/example_input.csv 8 > output_test4.txt 2> test4_metrics.txt
if [ $? -eq 0 ]; then
    echo -e "${GREEN}Test 4 passed${NC}"
else
    echo -e "${RED}Test 4 failed${NC}"
fi

echo -e "\n========================================="
echo "Performance Summary:"
echo "========================================="
for i in 1 2 3 4; do
    echo -e "\nTest $i metrics:"
    cat test${i}_metrics.txt 2>/dev/null | grep -E "(runtime|candidates|collapses)" || echo "No metrics available"
done

# Cleanup
rm -f output_test*.txt test*_metrics.txt

echo -e "\n${GREEN}All tests completed${NC}"
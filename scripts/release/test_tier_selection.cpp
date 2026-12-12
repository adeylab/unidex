// Standalone test: g++ -std=c++20 -Iinclude scripts/release/test_tier_selection.cpp -o /tmp/test_tier_selection
#include "unidex/tier_selection.hpp"
#include <cassert>
#include <iostream>

int main()
{
    using namespace unidex;
    const auto col = expand_tier_wells("A01:H01");
    assert((col == std::vector<std::string>{"A01","B01","C01","D01","E01","F01","G01","H01"}));
    assert(expand_tier_wells("A01:A12").size() == 12);
    assert(expand_tier_wells("A01:D12").size() == 48);
    assert(expand_tier_wells("A01:H12").size() == 96);
    assert(expand_tier_wells("A01:P24").size() == 384);
    assert(expand_tier_wells("A01:H02,A05:H06,A01").size() == 32);
    assert(expand_tier_wells("Z01:AA02").size() == 4);
    assert(expand_tier_wells("custom_id")[0] == "custom_id");
    assert(parse_tier_plate("plate[A01:H01]").ids->size() == 8);
    assert(!parse_tier_plate("plate").ids);
    for (const auto* invalid : {"H01:A01", "A12:A01", "A00:H00", "A01:H1", "A01:", "A01,,H12", "A01:ZZ999999"}) {
        bool rejected = false;
        try { (void)expand_tier_wells(invalid); }
        catch (const std::invalid_argument&) { rejected = true; }
        assert(rejected);
    }
    for (const auto* invalid : {"plate[]", "plate[A01]extra", "plate[A01][B01]", "plate]"}) {
        bool rejected = false;
        try { (void)parse_tier_plate(invalid); }
        catch (const std::invalid_argument&) { rejected = true; }
        assert(rejected);
    }
    std::cout << "NATIVE_RECTANGULAR_WELL_SELECTION=PASS\n";
}

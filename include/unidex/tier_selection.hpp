#pragma once

#include <algorithm>
#include <cctype>
#include <optional>
#include <regex>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace unidex {

// Plate coordinates are two-dimensional and inclusive. Individual IDs
// can be non-coordinate identifiers, but ranges must use well coordinates.
struct TierPlateSelection {
    std::string name;
    std::optional<std::vector<std::string>> ids;
};

inline std::string trim_tier_token(std::string s)
{
    const auto first = s.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return {};
    return s.substr(first, s.find_last_not_of(" \t\r\n") - first + 1);
}

inline std::vector<std::string> expand_tier_wells(const std::string& expression)
{
    static const std::regex well("^([A-Za-z]{1,3})([0-9]{1,6})$");
    auto row_number = [](const std::string& value) {
        unsigned n = 0;
        for (unsigned char c : value) n = n * 26 + std::toupper(c) - 'A' + 1;
        return n;
    };
    auto row_name = [](unsigned n) {
        std::string s;
        while (n) { --n; s.insert(s.begin(), static_cast<char>('A' + n % 26)); n /= 26; }
        return s;
    };
    std::vector<std::string> result;
    std::set<std::string> seen;
    auto append = [&](const std::string& id) {
        if (seen.insert(id).second) result.push_back(id);
        if (result.size() > 10000) throw std::invalid_argument("Too many wells in selection");
    };
    std::size_t start = 0;
    while (true) {
        const auto comma = expression.find(',', start);
        const auto token = trim_tier_token(expression.substr(start, comma - start));
        if (token.empty()) throw std::invalid_argument("Empty well selector");
        const auto colon = token.find(':');
        if (colon == std::string::npos) {
            append(token);
        } else {
            std::smatch a, b;
            const auto first = trim_tier_token(token.substr(0, colon));
            const auto last = trim_tier_token(token.substr(colon + 1));
            if (!std::regex_match(first, a, well) || !std::regex_match(last, b, well))
                throw std::invalid_argument("Invalid well range: " + token);
            const auto r1 = row_number(a[1].str()), r2 = row_number(b[1].str());
            const auto c1 = std::stoul(a[2].str()), c2 = std::stoul(b[2].str());
            const auto width = a[2].length();
            if (r2 < r1 || c1 == 0 || c2 < c1 || width != b[2].length() ||
                (static_cast<unsigned long long>(r2-r1)+1)*(c2-c1+1) > 10000)
                throw std::invalid_argument("Invalid or oversized well range: " + token);
            for (auto r = r1; r <= r2; ++r) {
                for (auto c = c1; c <= c2; ++c) {
                    auto digits = std::to_string(c);
                    if (digits.size() < static_cast<std::size_t>(width))
                        digits.insert(0, static_cast<std::size_t>(width) - digits.size(), '0');
                    append(row_name(r) + digits);
                }
            }
        }
        if (comma == std::string::npos) break;
        start = comma + 1;
    }
    return result;
}

inline TierPlateSelection parse_tier_plate(const std::string& expression)
{
    const auto value = trim_tier_token(expression);
    const auto open = value.find('[');
    if (open == std::string::npos) {
        if (value.empty() || value.find(']') != std::string::npos)
            throw std::invalid_argument("Invalid index selector: " + expression);
        return {value, std::nullopt};
    }
    if (open == 0 || value.back() != ']' || value.find('[', open + 1) != std::string::npos ||
        value.find(']', open + 1) != value.size()-1)
        throw std::invalid_argument("Invalid index selector: " + expression);
    const auto name = trim_tier_token(value.substr(0, open));
    if (name.empty()) throw std::invalid_argument("Empty index set name");
    return {name, expand_tier_wells(value.substr(open+1, value.size()-open-2))};
}

} // namespace unidex

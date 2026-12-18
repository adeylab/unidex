#pragma once

#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace unidex {

class OutputTemplate {

public:

    OutputTemplate(
        const std::string& pattern,
        const std::set<std::string>& allowed
    )
    {
        if (pattern.empty()) {
            throw std::invalid_argument(
                "Empty output template"
            );
        }

        std::size_t position = 0;

        while (position < pattern.size()) {

            const auto next =
                pattern.find_first_of(
                    "{}", position
                );

            if (next == std::string::npos) {

                tokens_.push_back({
                    false,
                    pattern.substr(position)
                });

                break;
            }

            if (next > position) {

                tokens_.push_back({
                    false,
                    pattern.substr(
                        position,
                        next - position
                    )
                });
            }

            if (pattern[next] != '{') {
                throw std::invalid_argument(
                    "Unexpected closing template brace"
                );
            }

            const auto end =
                pattern.find('}', next + 1);

            if (end == std::string::npos) {
                throw std::invalid_argument(
                    "Unclosed template placeholder"
                );
            }

            const auto name =
                pattern.substr(
                    next + 1,
                    end - next - 1
                );

            if (!allowed.contains(name)) {
                throw std::invalid_argument(
                    "Unknown template placeholder: "
                    + name
                );
            }

            tokens_.push_back({true, name});

            placeholders_.insert(name);

            position = end + 1;
        }
    }

    bool contains(
        const std::string& name
    ) const
    {
        return placeholders_.contains(name);
    }

    std::string render(
        const std::map<
            std::string,
            std::string
        >& values
    ) const
    {
        std::string result;

        for (const auto& token : tokens_) {

            if (token.placeholder) {

                result += values.at(token.value);

            } else {

                result += token.value;
            }
        }

        return result;
    }

    template<class Lookup>
    std::string render_lookup(Lookup&& lookup) const
    {
        std::string result;
        for (const auto& token : tokens_) {
            if (token.placeholder)
                result.append(lookup(std::string_view(token.value)));
            else
                result.append(token.value);
        }
        return result;
    }

private:

    struct Token {
        bool placeholder;
        std::string value;
    };

    std::vector<Token> tokens_;

    std::set<std::string> placeholders_;
};

} // namespace unidex

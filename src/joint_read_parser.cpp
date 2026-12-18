#include "unidex/profiling.hpp"
#include "unidex/joint_read_parser.hpp"
#include "unidex/p08_transition_cache.hpp"

#include <algorithm>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <utility>

namespace unidex {

namespace {

// Internal molecular search representation.
//
// Component identity and type are implicit in the
// architecture layer. Materialize the descriptive
// public ParsedComponent only for the selected path.

struct SearchComponent {

    std::size_t begin = 0;

    std::size_t end = 0;

    std::size_t distance = 0;

    std::optional<BarcodeMatch> barcode;

    std::optional<AdapterMatch> adapter;

    std::size_t length() const noexcept
    {
        return end - begin;
    }
};


constexpr std::size_t no_path =
    std::numeric_limits<std::size_t>::max();


struct PathNode {

    SearchComponent component;

    std::size_t predecessor = no_path;
};


using PathArena = std::vector<PathNode>;


struct ParseState {

    std::size_t distance = 0;

    std::size_t path = no_path;

    std::size_t depth = 0;

    bool barcode_ambiguous = false;

    bool output_ambiguous = false;
};


// Parser states are keyed by observed read position.
//
// Keep endpoints sorted to preserve RC2 traversal and
// deterministic representative-path selection.

class StateMap {

    using Entry = std::pair<std::size_t, ParseState>;

    std::vector<Entry> entries_;

public:

    using iterator = std::vector<Entry>::iterator;
    using const_iterator =
        std::vector<Entry>::const_iterator;

    StateMap()
    {
        entries_.reserve(16);
    }

    iterator lower_bound(std::size_t position)
    {
        return std::lower_bound(
            entries_.begin(),
            entries_.end(),
            position,
            [](const Entry& entry, std::size_t key) {
                return entry.first < key;
            }
        );
    }

    iterator find(std::size_t position)
    {
        auto it = lower_bound(position);

        if (
            it != entries_.end()
            && it->first == position
        ) {
            return it;
        }

        return entries_.end();
    }

    void emplace(
        std::size_t position,
        ParseState state
    )
    {
        auto it = lower_bound(position);

        if (
            it != entries_.end()
            && it->first == position
        ) {
            return;
        }

        entries_.emplace(
            it,
            position,
            std::move(state)
        );
    }

    iterator begin() noexcept
    {
        return entries_.begin();
    }

    iterator end() noexcept
    {
        return entries_.end();
    }

    const_iterator begin() const noexcept
    {
        return entries_.begin();
    }

    const_iterator end() const noexcept
    {
        return entries_.end();
    }

    bool empty() const noexcept
    {
        return entries_.empty();
    }

    std::size_t size() const noexcept
    {
        return entries_.size();
    }

    void clear() noexcept
    {
        entries_.clear();
    }

    void swap(StateMap& other) noexcept
    {
        entries_.swap(other.entries_);
    }

    std::size_t capacity() const noexcept
    {
        return entries_.capacity();
    }

    void release_storage() noexcept
    {
        std::vector<Entry>().swap(entries_);
    }
};


// Reusable, worker-local storage for the full parser.
//
// Capacity limits below govern retained memory only.
// They do not restrict the size of a valid search.

struct ParserWorkspace {

    StateMap states;

    StateMap next;

    PathArena arena;

    std::vector<SearchComponent> candidates;
    std::vector<AdapterMatch> adapter_candidates;

    bool in_use = false;

    void prepare()
    {
        states.clear();
        next.clear();

        arena.clear();
        candidates.clear();

        if (arena.capacity() < 64) {
            arena.reserve(64);
        }

        if (candidates.capacity() < 32) {
            candidates.reserve(32);
        }
    }

    void finish() noexcept
    {
        states.clear();
        next.clear();

        arena.clear();
        candidates.clear();

        // Avoid permanently retaining unusually large
        // allocations after pathological architectures.
        //
        // These are memory retention thresholds, not
        // candidate, read-length, or complexity limits.

        constexpr std::size_t state_capacity_limit =
            4096;

        constexpr std::size_t candidate_capacity_limit =
            4096;

        constexpr std::size_t arena_capacity_limit =
            16384;

        if (states.capacity() > state_capacity_limit) {
            states.release_storage();
        }

        if (next.capacity() > state_capacity_limit) {
            next.release_storage();
        }

        if (
            candidates.capacity()
            > candidate_capacity_limit
        ) {
            std::vector<SearchComponent>().swap(
                candidates
            );
        }

        adapter_candidates.clear();
        if (adapter_candidates.capacity() > candidate_capacity_limit)
            std::vector<AdapterMatch>().swap(adapter_candidates);

        if (arena.capacity() > arena_capacity_limit) {
            PathArena().swap(arena);
        }

        in_use = false;
    }
};


thread_local ParserWorkspace thread_parser_workspace;


// Acquire thread-local storage when available.
// Nested invocations use an isolated temporary workspace.
//
// RAII ensures that early returns and exceptions do not
// leave stale parser state or an acquired workspace.

class WorkspaceLease {

    std::optional<ParserWorkspace> fallback_;

    ParserWorkspace* workspace_ = nullptr;

public:

    WorkspaceLease()
    {
        if (thread_parser_workspace.in_use) {

            fallback_.emplace();

            workspace_ = &*fallback_;

        } else {

            workspace_ = &thread_parser_workspace;
        }

        workspace_->in_use = true;

        try {

            workspace_->prepare();

        } catch (...) {

            workspace_->finish();

            throw;
        }
    }

    ~WorkspaceLease() noexcept
    {
        workspace_->finish();
    }

    WorkspaceLease(const WorkspaceLease&) = delete;

    WorkspaceLease& operator=(
        const WorkspaceLease&
    ) = delete;

    ParserWorkspace& get() noexcept
    {
        return *workspace_;
    }
};


ComponentEquivalence effective_equivalence(
    const ReadComponent& component
)
{
    if (
        component.equivalence
        != ComponentEquivalence::Automatic
    ) {
        return component.equivalence;
    }

    switch (component.type) {

        case ReadComponentType::Umi:

            return ComponentEquivalence::ObservedSequence;

        case ReadComponentType::Insert:

            return ComponentEquivalence::ObservedInterval;

        default:

            return ComponentEquivalence::Ignore;
    }
}


bool different_barcode(
    const SearchComponent& a,
    const SearchComponent& b
)
{
    if (
        a.barcode.has_value()
        != b.barcode.has_value()
    ) {
        return true;
    }

    if (!a.barcode) {
        return false;
    }

    if (
        !a.barcode->assigned()
        || !b.barcode->assigned()
    ) {
        return true;
    }

    return a.barcode->barcode_index
        != b.barcode->barcode_index;
}


bool different_output(
    const SearchComponent& a,
    const SearchComponent& b,
    const ReadComponent& definition,
    std::string_view read
)
{
    switch (effective_equivalence(definition)) {

        case ComponentEquivalence::Ignore:

            return false;

        case ComponentEquivalence::ObservedSequence:

            return read.substr(a.begin, a.length())
                != read.substr(b.begin, b.length());

        case ComponentEquivalence::ObservedInterval:

            return a.begin != b.begin
                || a.end != b.end;

        case ComponentEquivalence::Automatic:

            break;
    }

    throw std::logic_error(
        "Unresolved component equivalence policy"
    );
}


// Merge two equally scoring prefixes.
//
// Both prefixes have the same future matching
// opportunities. Preserve any meaningful ambiguity
// while retaining one representative path.

// Compare two existing representative paths.
//
// Traverse from the terminal component toward the root.
// Component equivalence tests are independent and their
// results are accumulated using boolean OR.

void compare_paths(
    ParseState& retained,
    std::size_t retained_path,
    std::size_t incoming_path,
    std::size_t depth,
    const PathArena& arena,
    const std::vector<ReadComponent>& definitions,
    std::string_view read
)
{
    while (depth > 0) {

        if (
            retained_path == no_path
            || incoming_path == no_path
        ) {
            throw std::logic_error(
                "Incomplete parser predecessor path"
            );
        }

        --depth;

        const auto& a = arena[retained_path];
        const auto& b = arena[incoming_path];

        retained.barcode_ambiguous |=
            different_barcode(
                a.component,
                b.component
            );

        retained.output_ambiguous |=
            different_output(
                a.component,
                b.component,
                definitions.at(depth),
                read
            );

        retained_path = a.predecessor;
        incoming_path = b.predecessor;
    }

    if (
        retained_path != no_path
        || incoming_path != no_path
    ) {
        throw std::logic_error(
            "Parser predecessor depth mismatch"
        );
    }
}


void merge_equal_states(
    ParseState& retained,
    const ParseState& incoming,
    const PathArena& arena,
    const std::vector<ReadComponent>& definitions,
    std::string_view read
)
{
    if (retained.depth != incoming.depth) {
        throw std::logic_error(
            "Cannot merge different parser layers"
        );
    }

    retained.barcode_ambiguous |=
        incoming.barcode_ambiguous;

    retained.output_ambiguous |=
        incoming.output_ambiguous;

    compare_paths(
        retained,
        retained.path,
        incoming.path,
        retained.depth,
        arena,
        definitions,
        read
    );
}


void merge_equal_extension(
    ParseState& retained,
    const ParseState& prefix,
    const SearchComponent& component,
    const PathArena& arena,
    const std::vector<ReadComponent>& definitions,
    std::string_view read
)
{
    if (
        retained.depth != prefix.depth + 1
        || retained.path == no_path
    ) {
        throw std::logic_error(
            "Cannot merge different parser layers"
        );
    }

    retained.barcode_ambiguous |=
        prefix.barcode_ambiguous;

    retained.output_ambiguous |=
        prefix.output_ambiguous;

    if (
        component.barcode
        && component.barcode->status
            == BarcodeMatchStatus::Ambiguous
    ) {
        retained.barcode_ambiguous = true;
    }

    const auto& terminal =
        arena[retained.path];

    retained.barcode_ambiguous |=
        different_barcode(
            terminal.component,
            component
        );

    retained.output_ambiguous |=
        different_output(
            terminal.component,
            component,
            definitions.at(prefix.depth),
            read
        );

    compare_paths(
        retained,
        terminal.predecessor,
        prefix.path,
        prefix.depth,
        arena,
        definitions,
        read
    );
}


SearchComponent make_component(
    std::size_t begin,
    std::size_t end,
    std::size_t distance = 0
)
{
    SearchComponent result;

    result.begin = begin;

    result.end = end;

    result.distance = distance;

    return result;
}


void generate_candidates(
    const ReadComponent& component,
    std::string_view read,
    std::size_t begin,
    std::vector<SearchComponent>& result,
    std::vector<AdapterMatch>& adapter_candidates
)
{
    UNIDEX_PROFILE_SCOPE(CandidateGeneration);

    if (begin > read.size()) {
        throw std::logic_error(
            "Parser position exceeds read length"
        );
    }

    const auto available =
        read.size() - begin;

    result.clear();

    switch (component.type) {

        case ReadComponentType::Barcode:
            component.barcode_matcher->match_lengths(
                read.substr(begin), component.observed_lengths,
                [&](std::size_t length, const BarcodeMatch& match) {
                    if (!match.assigned()
                        && match.status != BarcodeMatchStatus::Ambiguous) {
                        return;
                    }
                    auto parsed = make_component(
                        begin, begin + length, *match.distance);
                    parsed.barcode = match;
                    result.push_back(std::move(parsed));
                });
            break;


        case ReadComponentType::Adapter: {
            const auto append=[&](AdapterMatch match, std::size_t offset) {
                match.begin+=offset;
                match.end+=offset;
                auto parsed=make_component(match.begin,match.end,match.distance);
                parsed.adapter=match;
                result.push_back(std::move(parsed));
            };
            if (const auto* cached=p08memo::adapter(component.adapter_matcher,read.substr(begin))) {
                for(const auto& match:*cached) append(match,begin);
            } else {
                component.adapter_matcher->match_at_into(read,begin,adapter_candidates);
                for(const auto& match:adapter_candidates) append(match,0);
            }
            break;
        }


        case ReadComponentType::Umi:
        case ReadComponentType::Discard:

            if (
                component.fixed_length <= available
            ) {

                result.push_back(
                    make_component(
                        begin,
                        begin + component.fixed_length
                    )
                );
            }

            break;


        case ReadComponentType::Insert:

            if (
                available >= component.minimum_length
            ) {

                result.push_back(
                    make_component(
                        begin,
                        read.size()
                    )
                );
            }

            break;
    }

}


void validate_components(
    std::vector<ReadComponent>& components
)
{
    if (components.empty()) {

        throw std::invalid_argument(
            "Read architecture cannot be empty"
        );
    }

    std::set<std::string> ids;

    for (
        std::size_t i = 0;
        i < components.size();
        ++i
    ) {

        auto& component = components[i];

        if (
            component.id.empty()
            || !ids.insert(component.id).second
        ) {

            throw std::invalid_argument(
                "Empty or duplicate component ID"
            );
        }

        if (
            component.type != ReadComponentType::Barcode
            && component.barcode_matcher
        ) {

            throw std::invalid_argument(
                "Unexpected barcode matcher: "
                + component.id
            );
        }

        if (
            component.type != ReadComponentType::Adapter
            && component.adapter_matcher
        ) {

            throw std::invalid_argument(
                "Unexpected adapter matcher: "
                + component.id
            );
        }

        switch (component.type) {

            case ReadComponentType::Barcode:

                if (
                    !component.barcode_matcher
                    || component.observed_lengths.empty()
                ) {

                    throw std::invalid_argument(
                        "Barcode component lacks matcher "
                        "or observed lengths: "
                        + component.id
                    );
                }

                std::sort(
                    component.observed_lengths.begin(),
                    component.observed_lengths.end()
                );

                if (
                    component.observed_lengths.front() == 0
                ) {

                    throw std::invalid_argument(
                        "Zero-length barcode observation"
                    );
                }

                component.observed_lengths.erase(
                    std::unique(
                        component.observed_lengths.begin(),
                        component.observed_lengths.end()
                    ),
                    component.observed_lengths.end()
                );

                break;


            case ReadComponentType::Adapter:

                if (!component.adapter_matcher) {

                    throw std::invalid_argument(
                        "Adapter component lacks matcher: "
                        + component.id
                    );
                }

                // Required structural adapters must
                // align to a complete reference adapter.

                if (
                    component.adapter_matcher->options()
                        .allow_terminal_partial
                ) {

                    throw std::invalid_argument(
                        "Partial alignment is not permitted "
                        "for a required structural adapter: "
                        + component.id
                    );
                }

                break;


            case ReadComponentType::Umi:
            case ReadComponentType::Discard:

                if (component.fixed_length == 0) {

                    throw std::invalid_argument(
                        "Fixed component length must "
                        "be positive: " + component.id
                    );
                }

                break;


            case ReadComponentType::Insert:

                if (i + 1 != components.size()) {

                    throw std::invalid_argument(
                        "Remaining-read insert must be "
                        "the final component"
                    );
                }

                break;
        }
    }
}

} // anonymous namespace


JointReadParser::JointReadParser(
    std::vector<ReadComponent> components,
    const JointParserOptions& options
)
    : components_(std::move(components)),
      options_(options)
{
    if (
        options_.maximum_candidate_extensions == 0
    ) {

        throw std::invalid_argument(
            "Candidate extension limit must be positive"
        );
    }

    validate_components(components_);
}


ReadParseResult JointReadParser::parse_full(
    std::string_view read,
    std::size_t start
) const
{
    

    if (start > read.size()) {

        throw std::out_of_range(
            "Parser start exceeds read length"
        );
    }

    ReadParseResult result;

    WorkspaceLease workspace_lease;

    auto& workspace = workspace_lease.get();

    auto& states = workspace.states;
    auto& next = workspace.next;
    auto& arena = workspace.arena;
    auto& candidates = workspace.candidates;

    states.emplace(start, ParseState{});

    result.maximum_active_states = 1;

    for (const auto& definition : components_) {

        next.clear();

        for (
            const auto& [position, state]
            : states
        ) {

            generate_candidates(
                definition,
                read,
                position,
                candidates,
                workspace.adapter_candidates
            );

            for (const auto& component : candidates) {

                if (
                    result.candidate_extensions
                    >= options_.maximum_candidate_extensions
                ) {

                    result.status =
                        ReadParseStatus::ComplexityLimit;

                    result.failed_component =
                        definition.id;

                    return result;
                }

                ++result.candidate_extensions;

                if (
                    component.distance
                    > std::numeric_limits<std::size_t>::max()
                        - state.distance
                ) {

                    throw std::overflow_error(
                        "Architecture score overflow"
                    );
                }

                const auto score =
                    state.distance + component.distance;

                auto existing =
                    next.find(component.end);

                // Identical observed position and
                // remaining architecture: the higher
                // scoring prefix can never win.

                if (
                    existing != next.end()
                    && score > existing->second.distance
                ) {

                    ++result.dominated_extensions;

                    continue;
                }

                // Equal-score states need ambiguity
                // comparison only, not a new path.

                if (
                    existing != next.end()
                    && score == existing->second.distance
                ) {

                    const bool had_ambiguity =
                        existing->second.barcode_ambiguous
                        || existing->second.output_ambiguous;

                    merge_equal_extension(
                        existing->second,
                        state,
                        component,
                        arena,
                        components_,
                        read
                    );

                    if (
                        !had_ambiguity
                        && !existing->second.barcode_ambiguous
                        && !existing->second.output_ambiguous
                    ) {
                        ++result.equivalent_extensions;
                    }

                    continue;
                }

                ParseState candidate = state;

                candidate.distance = score;

                candidate.path = arena.size();

                candidate.depth = state.depth + 1;

                arena.push_back(
                    PathNode{
                        component,
                        state.path
                    }
                );

                if (
                    component.barcode
                    && component.barcode->status
                        == BarcodeMatchStatus::Ambiguous
                ) {

                    candidate.barcode_ambiguous = true;
                }

                if (existing == next.end()) {

                    next.emplace(
                        component.end,
                        std::move(candidate)
                    );

                } else if (
                    score < existing->second.distance
                ) {

                    // The previous state, including its
                    // ambiguity, has been superseded.

                    existing->second =
                        std::move(candidate);

                    ++result.dominated_extensions;

                }
            }
        }

        if (next.empty()) {

            result.failed_component =
                definition.id;

            return result;
        }

        result.maximum_active_states =
            std::max(
                result.maximum_active_states,
                next.size()
            );

        states.swap(next);
    }

    // Consider only complete prescribed architectures.

    std::optional<ParseState> best;

    for (const auto& [position, state] : states) {

        if (
            options_.require_complete_consumption
            && position != read.size()
        ) {

            continue;
        }

        if (
            !best
            || state.distance < best->distance
        ) {

            best = state;

            result.optimal_endpoint_count = 1;

        } else if (
            state.distance == best->distance
        ) {

            ++result.optimal_endpoint_count;

            merge_equal_states(
                *best,
                state,
                arena,
                components_,
                read
            );
        }
    }

    if (!best) {

        result.failed_component =
            "complete_consumption";

        return result;
    }

    result.total_distance =
        best->distance;

    // Never resolve meaningful ties by registry
    // ordering or iteration ordering.

    if (best->barcode_ambiguous) {

        result.status =
            ReadParseStatus::AmbiguousBarcode;

        return result;
    }

    if (best->output_ambiguous) {

        result.status =
            ReadParseStatus::AmbiguousBoundary;

        return result;
    }

    result.status =
        ReadParseStatus::Assigned;

    if (best->depth != components_.size()) {
        throw std::logic_error(
            "Selected parser architecture depth mismatch"
        );
    }

    result.components.resize(best->depth);

    auto node_index = best->path;

    for (
        std::size_t i = best->depth;
        i > 0;
        --i
    ) {
        if (node_index == no_path) {
            throw std::logic_error(
                "Incomplete selected parser architecture"
            );
        }

        const auto& node = arena[node_index];

        const auto& source = node.component;

        const auto& definition =
            components_.at(i - 1);

        auto& component =
            result.components[i - 1];

        component.id = definition.id;

        component.type = definition.type;

        component.begin = source.begin;

        component.end = source.end;

        component.distance = source.distance;

        component.barcode = source.barcode;

        component.adapter = source.adapter;

        node_index = node.predecessor;
    }

    if (node_index != no_path) {
        throw std::logic_error(
            "Selected parser architecture exceeds depth"
        );
    }

    return result;
}


const std::vector<ReadComponent>&
JointReadParser::components() const noexcept
{
    return components_;
}


const char* read_parse_status_name(
    ReadParseStatus status
) noexcept
{
    switch (status) {

        case ReadParseStatus::Assigned:
            return "assigned";

        case ReadParseStatus::NoValidArchitecture:
            return "no_valid_architecture";

        case ReadParseStatus::AmbiguousBarcode:
            return "ambiguous_barcode";

        case ReadParseStatus::AmbiguousBoundary:
            return "ambiguous_boundary";

        case ReadParseStatus::ComplexityLimit:
            return "complexity_limit";
    }

    return "unknown";
}


const char* read_component_type_name(
    ReadComponentType type
) noexcept
{
    switch (type) {

        case ReadComponentType::Barcode:
            return "barcode";

        case ReadComponentType::Adapter:
            return "adapter";

        case ReadComponentType::Umi:
            return "umi";

        case ReadComponentType::Discard:
            return "discard";

        case ReadComponentType::Insert:
            return "insert";
    }

    return "unknown";
}

} // namespace unidex

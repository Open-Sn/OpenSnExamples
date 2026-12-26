#include <algorithm>
#include <cstdint>
#include <vector>
bool check(const std::vector<std::uint32_t>& v) { return std::is_sorted(v.begin(), v.end()); }

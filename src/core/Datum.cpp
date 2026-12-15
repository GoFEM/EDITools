#include "core/Datum.h"
#include <algorithm>
#include <cctype>
#include <stdexcept>

namespace {
struct ScalarType {
    const char *name;
    RealDataType type;
    RealDataType companion = InvalidType;
};
constexpr ScalarType types[] = {
    {"RhoZxx", RhoZxx}, {"PhsZxx", PhsZxx},
    {"RhoZxy", RhoZxy}, {"PhsZxy", PhsZxy},
    {"RhoZyx", RhoZyx}, {"PhsZyx", PhsZyx},
    {"RhoZyy", RhoZyy}, {"PhsZyy", PhsZyy},
    {"RealZxx", RealZxx, ImagZxx}, {"ImagZxx", ImagZxx, RealZxx},
    {"RealZxy", RealZxy, ImagZxy}, {"ImagZxy", ImagZxy, RealZxy},
    {"RealZyx", RealZyx, ImagZyx}, {"ImagZyx", ImagZyx, RealZyx},
    {"RealZyy", RealZyy, ImagZyy}, {"ImagZyy", ImagZyy, RealZyy},
    {"RealTzx", RealTzx, ImagTzx}, {"ImagTzx", ImagTzx, RealTzx},
    {"RealTzy", RealTzy, ImagTzy}, {"ImagTzy", ImagTzy, RealTzy},
    {"PTxx", PTxx}, {"PTxy", PTxy}, {"PTyx", PTyx}, {"PTyy", PTyy}
};
}

namespace Datum {
RealDataType convert_string_to_type(const std::string &code)
{
    if(!code.empty() && code.find_first_not_of("0123456789") == std::string::npos) {
        const auto numeric = std::stoul(code);
        for(const auto &entry: types)
            if(numeric == entry.type) return entry.type;
    } else {
        for(const auto &entry: types) {
            const std::string name(entry.name);
            if(code.size() == name.size() && std::equal(code.begin(), code.end(), name.begin(),
                [](unsigned char a, unsigned char b) { return std::tolower(a) == std::tolower(b); }))
                return entry.type;
        }
    }
    throw std::runtime_error("Unknown data type " + code);
}

std::string convert_type_to_string(RealDataType type)
{
    for(const auto &entry: types)
        if(type == entry.type) return entry.name;
    return {};
}

RealDataType get_complex_complement(RealDataType type)
{
    for(const auto &entry: types)
        if(type == entry.type) return entry.companion;
    return InvalidType;
}
}

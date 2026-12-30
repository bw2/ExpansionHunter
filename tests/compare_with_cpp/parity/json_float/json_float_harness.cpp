// Prints nlohmann::json's text of each double read from stdin as a 16-digit hex bit pattern, one per line.
#include <cinttypes>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <string>

#include "thirdparty/json/json.hpp"

int main()
{
    std::string line;
    while (std::getline(std::cin, line))
    {
        const std::uint64_t bits = std::stoull(line, nullptr, 16);
        double value;
        std::memcpy(&value, &bits, sizeof value);
        std::cout << nlohmann::json(value).dump() << '\n';
    }
    return 0;
}

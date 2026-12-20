#include <string>


std::string add_commas_at_thousands(std::string n) {
    // Digits start after a leading minus sign, which must not be followed by a comma (-100, not -,100)
    const int firstDigit = (!n.empty() && n[0] == '-') ? 1 : 0;
    // Loop to insert commas for thousands separators in the string
    for (int i = static_cast<int>(n.length()) - 3; i > firstDigit; i -= 3) {
        n.insert(i, ",");
    }

    return n;
}

std::string add_commas_at_thousands(int n) {
	return add_commas_at_thousands(std::to_string(n));
}

std::string add_commas_at_thousands(long n) {
	return add_commas_at_thousands(std::to_string(n));
}

std::string add_commas_at_thousands(unsigned long n) {
	return add_commas_at_thousands(std::to_string(n));
}

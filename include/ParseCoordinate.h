//
//  ParseCoordinate.h
//  HiCapTools
//
//  Reads a genomic coordinate from an input file field.
//
//  std::stoi stops at the first character that is not a digit, so a coordinate written in scientific notation
//  (e.g. "2.1e+07", as R writes 21000000) was read as 2, silently turning a 120 bp probe into a 21 Mb one.
//  ParseCoordinate reads plain integers as before, reads whole numbers written in other notations ("2.1e+07",
//  "21000000.0") with a warning, and stops with a clear message on anything else.
//

#ifndef PARSECOORDINATE_H
#define PARSECOORDINATE_H

#include <string>
#include <iostream>
#include <cmath>
#include <climits>
#include <cstdlib>
#include <cctype>

inline int ParseCoordinate(const std::string& raw, const std::string& context){
    size_t b = 0, e = raw.size();
    while(b < e && std::isspace(static_cast<unsigned char>(raw[b]))) ++b;
    while(e > b && std::isspace(static_cast<unsigned char>(raw[e - 1]))) --e;
    const std::string s = raw.substr(b, e - b);
    bool plain = !s.empty();
    for(size_t i = 0; i < s.size(); ++i){
        const char c = s[i];
        if(!(std::isdigit(static_cast<unsigned char>(c)) || (i == 0 && (c == '-' || c == '+')))){ plain = false; break; }
    }
    if(plain && s.size() > (std::isdigit(static_cast<unsigned char>(s[0])) ? 0u : 1u)){
        const long v = std::strtol(s.c_str(), nullptr, 10);
        if(v >= INT_MIN && v <= INT_MAX)
            return static_cast<int>(v);
    }
    // not a plain integer: accept only a whole number in another notation
    char* stop = nullptr;
    const double d = s.empty() ? NAN : std::strtod(s.c_str(), &stop);
    if(!s.empty() && stop == s.c_str() + s.size() && std::isfinite(d) && d == std::floor(d) && d >= INT_MIN && d <= INT_MAX){
        const int v = static_cast<int>(d);
        std::cerr << "##Warning## : coordinate '" << s << "' read as " << v << " (" << context << ")" << std::endl;
        return v;
    }
    std::cerr << "!!Error!! : '" << raw << "' is not a valid coordinate (" << context << ")" << std::endl;
    std::exit(1);
}

#endif // PARSECOORDINATE_H

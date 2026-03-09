#include "RuntimeParameters_cppAPI.hxx"
#include "constants.h"

#include <cstdlib>
#include <iostream>
#include <string>
#include <ISO_Fortran_binding.h>
#include <algorithm>
 
const std::string WHITESPACE = " \n\r\t\f\v";
 
std::string ltrim(const std::string &s)
{
    size_t start = s.find_first_not_of(WHITESPACE);
    return (start == std::string::npos) ? "" : s.substr(start);
}
 
std::string rtrim(const std::string &s)
{
    size_t end = s.find_last_not_of(WHITESPACE);
    return (end == std::string::npos) ? "" : s.substr(0, end + 1);
}
 
std::string trim(const std::string &s) {
    return rtrim(ltrim(s));
}


void rp_getFlash(const char *name, double &value)
{
    rp_getReal(name, value);
}

void rp_getFlash(const char *name, int &value)
{
    rp_getInt(name, value);
}

std::string rp_getFlashStr(const char *name)
{
    char *rpVal = (char*)malloc(MAX_STRING_LENGTH*sizeof(char));
    rp_getStr(name, &rpVal);
    const std::string outval =  rpVal;
    free(rpVal);
    return outval;
}

void rp_getFlash(const char *name, bool &value)
{
    rp_getLog(name, value);
}

template<>
void rp_get(const char* nameconst, std::string &val)
{
    val = rtrim(rp_getFlashStr(nameconst));
};

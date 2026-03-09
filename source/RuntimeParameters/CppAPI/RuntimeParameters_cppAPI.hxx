#ifndef RUNTIMEPARAMETERS_CPPAPI_H
#define RUNTIMEPARAMETERS_CPPAPI_H

#include "ISO_Fortran_binding.h"
#include <string>
#include <cstring>

extern "C"
{
    void rp_addReal(const char *name, double value);
    void rp_addInt (const char *name, int    value);
    void rp_addStr (const char *name, char   *value[]);
    void rp_addLog (const char *name, bool   value);

    void rp_getReal(const char *name, double &value);
    void rp_getInt (const char *name, int    &value);
    void rp_getStr (const char *name, char   *value[]);
    void rp_getLog (const char *name, bool   &value);

    void rp_setReal(const char *name, double &value);
    void rp_setInt (const char *name, int    &value);
    void rp_setStr (const char *name, const char *value);
    void rp_setLog (const char *name, int   &value);

    void rpc_getOpt(const char *optString, int &hasValue, int &exists, char *optValue[]);
}

void        rp_getFlash   (const char *name, double &value);
void        rp_getFlash   (const char *name, int    &value);
void        rp_getFlash   (const char *name, bool   &value);
std::string rp_getFlashStr(const char *name);


template<typename T>
void rp_get(const char* nameconst, T &val)
{
    rp_getFlash(nameconst, val);
}
template<>
void rp_get(const char* nameconst, std::string &val);

// this one is necessary for the python bindings since numbers are immutable in Python
template<typename T>
T RuntimeParameters_get(const char *name, T &value)
{
    T val;
    rp_get<T>(name, val);
    return val;
}

extern "C"
{
   void RuntimeParameters_readPy();
   void rp_sync();
}

#endif

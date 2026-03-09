#ifndef RUNTIMEPARAMETERS_CAPI_HXX
#define RUNTIMEPARAMETERS_CAPI_HXX

#include "ISO_Fortran_binding.h"
#include <string>
#include <cstring>

extern "C"
{
    void rp_getReal(CFI_cdesc_t *name, double *value);
    void rp_getInt(CFI_cdesc_t *name, int *value);
    void rp_getStr(CFI_cdesc_t *name, char* value[]);
    void rp_getLog(CFI_cdesc_t *name, bool *value);
}

void rp_getFlash(CFI_cdesc_t *name, double *value);
void rp_getFlash(CFI_cdesc_t *name, int    *value);
void rp_getFlash(CFI_cdesc_t *name, std::string *value);
void rp_getFlash(CFI_cdesc_t *name, bool   *value);

void rp_get(const char* nameconst, std::string *val);

template<typename T>
void rp_get(const char* nameconst, T *val)
{
    char *name = (char*)nameconst;
    CFI_cdesc_t name_desc;
    int retval = CFI_establish  ( &name_desc
                                , name
                                , CFI_attribute_other
                                , CFI_type_char
                                , strlen(name)
                                , 0
                                , NULL
                                );
    rp_getFlash(&name_desc, val);
    name = NULL;
    
}
// this one is necessary for the python bindings since numbers are immutable in Python
template<typename T>
T RuntimeParameters_get(const char *name, T *value)
{
    T val;
    rp_get<T>(name, &val);
    return val;
}

#endif

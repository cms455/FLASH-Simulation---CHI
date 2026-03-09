#include "RuntimeParameters_cAPI.hxx"
#include "constants.h"

#include <iostream>
#include <string>
#include <ISO_Fortran_binding.h>


void rp_getFlash(CFI_cdesc_t *name, double *value)
{
    rp_getReal(name, value);
}

void rp_getFlash(CFI_cdesc_t *name, int *value)
{
    rp_getInt(name, value);
}

void rp_getFlash(CFI_cdesc_t *name, std::string value)
{
    // this one is a pita
    // need to allocate a char* which rp_getStr will truncate from the
    // fortran retrieved string RP
    char *rpVal[MAX_STRING_LENGTH];
    rp_getStr(name, rpVal);
    value = std::string(*rpVal);
}

void rp_getFlash(CFI_cdesc_t *name, bool *value)
{
    rp_getLog(name, value);
}

void rp_get(const char* nameconst, std::string *val)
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

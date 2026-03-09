#ifndef DRIVER_CPPAPI_H
#define DRIVER_CPPAPI_H

extern "C"
{
    void dr_initParallel();
    void dr_initFlash();
    void dr_evolveFlash();
    void dr_finalizeFlash();
}

#else
#endif

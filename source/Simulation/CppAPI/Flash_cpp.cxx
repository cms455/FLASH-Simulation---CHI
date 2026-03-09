#include "Driver_cppAPI.hxx"

// the following comes from this discussion:
// https://fortran-lang.discourse.group/t/c-interoperability-command-line-arguments/5773/6
// we can initialize the fortran runtime environment, but it needs to be handled
// for possible supported compilers
#if defined(__INTEL_COMPILER)
// Routines from libifcore
extern "C"
{
   void for_rtl_init_ (int *, char **);
   int for_rtl_finish_ ( );
}
// Wrappers
#define fc_init(argc,argv) \
    for_rtl_init_(&argc,argv)
#define fc_finish() \
    for_rtl_finish_()
#elif defined(__GNUC__)
// Routines from libgfortran
extern "C" {
   void _gfortran_set_args(int, char **);
}
// Wrappers
#define fc_init(argc,argv) \
    _gfortran_set_args(argc,argv)
#define fc_finish()

#else
#define fc_init(argc,argv)
#define fc_finish()

#endif

int main(int argc, char **argv)
{
    fc_init(argc,argv);
    dr_initParallel();
    dr_initFlash();
    dr_evolveFlash();
    dr_finalizeFlash();
    fc_finish();
    return 0;
}

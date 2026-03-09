#ifdef __cplusplus
extern "C" 
{
#endif

    void gr_bcApplyToRegionSpecialized(const int &bcType, const int &gridDataStruct, const int &guard, const int &axis, const int &face,
                                       double *regionData, const int *regionSize, bool &applied, const int &blockHandle,
                                       const int &secondDir, const int &thirdDir, const int *endPoints, const int *blkLimits);

#ifdef __cplusplus
}
#endif

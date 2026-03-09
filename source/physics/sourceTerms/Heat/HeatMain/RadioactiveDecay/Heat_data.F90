Module Heat_data

  real, save :: ht_x0, ht_y0, ht_z0
  real, save :: ht_stat, ht_q, ht_sig, ht_tstar, ht_t0, ht_tau
  real, save :: ht_tmin
  logical, save :: useHeat, ht_applyHeating
  integer, save :: ht_meshMe, ht_numProcs, ht_meshComm
  integer, save :: ht_iprimeVar, ht_depoVar, ht_heatAccumVar

!
end Module Heat_data

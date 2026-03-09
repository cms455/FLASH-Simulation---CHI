
 
  call RuntimeParameters_get("gr_hypre%s_SolverType", solver)
  call RuntimeParameters_get("gr_hypre%s_PcType", pc)
  call RuntimeParameters_get("gr_hypre%s_SlopeLimType", slopelim)
  
  call RuntimeParameters_mapStrToInt(solver,gr_hypreSolutions(%d)%%SolverType)
  call RuntimeParameters_mapStrToInt(pc,gr_hypreSolutions(%d)%%precondType)
  call RuntimeParameters_mapStrToInt(slopelim,gr_hypreSolutions(%d)%%SlopeLimType)
  
  call RuntimeParameters_get("gr_hypre%s_RelTol",  gr_hypreSolutions(%d)%%RelTol)
  call RuntimeParameters_get("gr_hypre%s_AbsTol",  gr_hypreSolutions(%d)%%AbsTol)
  gr_hypreSolutions(%d)%%AbsTolEff = gr_hypreSolutions(%d)%%AbsTol !may be changed by solver implementation
  call RuntimeParameters_get("gr_hypre%s_SolverAutoAbsTolFact", gr_hypreSolutions(%d)%%AutoAbsTolFact)
  if (gr_hypreSolutions(%d)%%AutoAbsTolFact < 0.0) then
     gr_hypreSolutions(%d)%%AutoAbsTolFact = abs(gr_hypreSolutions(%d)%%AutoAbsTolFact) * gr_hypreSolutions(%d)%%RelTol
  end if
  call RuntimeParameters_get("gr_hypre%s_CfTol",   gr_hypreSolutions(%d)%%CfTol)
  call RuntimeParameters_get("gr_hypre%s_MinIter", gr_hypreSolutions(%d)%%MinIter)
  call RuntimeParameters_get("gr_hypre%s_MaxIter", gr_hypreSolutions(%d)%%MaxIter)

  call RuntimeParameters_get("gr_hypre%s_PrintSolveInfo", gr_hypreSolutions(%d)%%PrintSolveInfo)
  
  call RuntimeParameters_get("gr_hypre%s_InfoLevel", gr_hypreSolutions(%d)%%InfoLevel)
  
  call RuntimeParameters_get("gr_hypre%s_FloorType", gr_hypreSolutions(%d)%%FloorType)
  call RuntimeParameters_get("gr_hypre%s_Floor",    gr_hypreSolutions(%d)%%Floor)

  call RuntimeParameters_get("gr_hypre%s_Use2Norm",    gr_hypreSolutions(%d)%%Use2Norm)
  call RuntimeParameters_get("gr_hypre%s_RecomputeResidual",  gr_hypreSolutions(%d)%%RecomputeResidual)
  call RuntimeParameters_get("gr_hypre%s_RecomputeResidualP", gr_hypreSolutions(%d)%%RecomputeResidualP)
  call RuntimeParameters_get("gr_hypre%s_RelChange",   gr_hypreSolutions(%d)%%RelChange)

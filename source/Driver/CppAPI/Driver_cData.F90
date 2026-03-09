function drc_simTime() result(f) bind(c,name="dr_simTime")
        use iso_c_binding
        use Driver_data, ONLY: dr_simTime
        real(c_double) :: f
        f = dr_simTime
end function drc_simTime


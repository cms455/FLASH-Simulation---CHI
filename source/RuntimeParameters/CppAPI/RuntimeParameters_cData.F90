function rpc_readPar() result(f) bind(C, name="rp_readPar")
      use iso_c_binding
      use RuntimeParameters_data, ONLY: rp_readPar
      logical(c_bool) :: f
      f = rp_readPar
end function rpc_readPar

function rpc_globalMe() result(f) bind(C, name="rp_globalMe")
      use iso_c_binding
      use RuntimeParameters_data, ONLY: rp_globalMe
      integer(c_int) :: f
      f = rp_globalMe
end function rpc_globalMe

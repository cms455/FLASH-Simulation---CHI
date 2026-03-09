Module RuntimeParameters_cInterface
   implicit none
   interface
      subroutine RuntimeParameters_readPy() bind(C,name="RuntimeParameters_readPy")
            implicit none
      end subroutine RuntimeParameters_readPy
   end interface
end module RuntimeParameters_cInterface

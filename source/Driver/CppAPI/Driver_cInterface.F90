subroutine dr_initParallel() bind(C,name="dr_initParallel")
        use Driver_interface, ONLY: Driver_initParallel
        use iso_c_binding
        implicit none
        call Driver_initParallel()
end subroutine dr_initParallel

subroutine dr_initFlash() bind(C,name="dr_initFlash")
        use Driver_interface, ONLY: Driver_initFlash
        use iso_c_binding
        implicit none
        call Driver_initFlash()
end subroutine dr_initFlash

subroutine dr_evolveFlash() bind(C,name="dr_evolveFlash")
        use Driver_interface, ONLY: Driver_evolveFlash
        use iso_c_binding
        implicit none
        call Driver_evolveFlash()
end subroutine dr_evolveFlash

subroutine dr_finalizeFlash() bind(C,name="dr_finalizeFlash")
        use Driver_interface, ONLY: Driver_finalizeFlash
        use iso_c_binding
        implicit none
        call Driver_finalizeFlash()
end subroutine dr_finalizeFlash

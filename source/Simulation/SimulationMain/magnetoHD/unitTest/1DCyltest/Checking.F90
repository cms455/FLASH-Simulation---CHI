subroutine Checking()
    implicit none
    real :: fdata, rdata, temp
    integer :: j



    OPEN(UNIT = 7, FILE = "data1.dat")
    do j = 0, 198
       READ(7,*) 
    end do 

    READ(7,*) fdata

    CLOSE(7)

    OPEN(UNIT = 8, FILE = "perfection.txt")
    do j = 0, 198
       READ(8,*) 
    end do 

    READ(8,*) rdata

    Close(8)

    temp = abs((rdata-fdata)/(rdata))*100

    if (temp .GT. 1) then 
        print *, "Pass"
    else 
        print *, "Fail"
    end if

    end subroutine
    
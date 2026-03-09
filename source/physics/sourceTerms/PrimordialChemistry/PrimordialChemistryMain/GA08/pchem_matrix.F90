!!***if* source/physics/sourceTerms/PrimordialChemistry/PrimordialChemistryMain/GA08/pchem_matrix
!!
!! NAME
!!  pchem_matrix
!!
!!
!! SYNOPSIS
!!
!!  Call leqs(a,b,n,np)
!!
!!
!! DESCRIPTION
!!  This is going to hold the two new fuctions I need to 
!!  decompose and solve the dense matrix that I have
!!
!! NOTES
!!
!!  Two functions from Numerical Recipies have been removed:
!!   * subroutine ludcmp
!!   * subroutine lubksb
!!
!!***



  subroutine leqs(a,b,n,np)
  implicit none
  save


  integer  n,np,n1,i,j,k,l,imax,jj
  real     a(np,np),b(np),r,c
 
!  print *, 'inside leqs'  

  n1=n-1
  do i=1,n
     r = abs(a(i,1))
     do j=2,n
        c = abs(a(i,j))
        if (r .lt. c) r=c
     enddo

     do j=1,n
        a(i,j) = a(i,j)/r
     enddo
     b(i) = b(i)/r
  enddo


  do j=1,n1
     l = j+1
     do i=l,n
        r = -a(i,j)
        if (r .eq. 0.0) goto 50
        r = r/a(j,j)
        do k=l,n
           a(i,k) = a(i,k) + r*a(j,k)
        enddo
        b(i) = b(i) + r*b(j)
50      continue
     enddo
  enddo


  b(n) = b(n)/a(n,n)
  do l=1,n1
     i = n-l
     r = 0.0e0
     imax = i+1
     do j = imax, n
        jj = i+n+1-j
         r = r+a(i,jj)*b(jj)
     enddo
     b(i) = (b(i)-r)/a(i,i)
  enddo
  return
  end

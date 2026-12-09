! count_wall_int.f90
! Prints the number of particles per unit wall area, N/A, in the layer next to
! the LEFT hard wall of a Tramonto 1D density profile (dft_dens.dat).
!
! Usage:
!   ./count_wall  [file]  [x_cut]
!     file  : density profile (default: dft_dens.dat)
!     z_cut : layer thickness measured from contact (default: first minimum)


program count_wall_int
  implicit none
  integer nmax
  parameter (nmax = 200000)
  real*8 x(nmax), rho(nmax)
  real*8 a, b, z_cut, x_end, rho_end, nsum
  integer n, i, ic, ios
  character*256 line, arg

  if (command_argument_count() < 1) stop 'Usage: ./count_wall z_cut'
  call get_command_argument(1, arg)
  read(arg, *) z_cut

!----------- read the density profile ----------
  open(10, file='dft_dens.dat', status='old')
  n = 0
  do
     read(10, '(a)', iostat=ios) line
     if (ios /= 0) exit
     read(line, *, iostat=ios) a, b
     if (ios /= 0) cycle
     n = n + 1
     x(n) = a
     rho(n) = b
  end do
  close(10)

!----------- contact plane ----------
  do i = 1, n
     if (rho(i) > 1.0d-12) exit
  end do
  if (i > n) stop 'Density is zero everywhere'
  ic = i

  x_end = x(ic) + z_cut
  if (x_end > x(n)) stop 'z_cut beyond the end of the profile'

!----------- trapezoidal integration from x(ic) to x_end ----------
  nsum = 0.0d0
  i = ic + 1
  do while (x(i) < x_end)
     nsum = nsum + 0.5d0*(rho(i-1) + rho(i))*(x(i) - x(i-1))
     i = i + 1
  end do
  rho_end = rho(i-1) + (rho(i) - rho(i-1))*(x_end - x(i-1))/(x(i) - x(i-1))
  nsum = nsum + 0.5d0*(rho(i-1) + rho_end)*(x_end - x(i-1))

  write(*, '(a, f12.6)') 'Surface density = ', nsum

end program count_wall_int
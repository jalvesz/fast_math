  real(wp), intent(in) :: a
  real(wp), intent(inout) :: s
  real(wp), intent(inout) :: c
  ! -- internal variables
  real(wp) :: t
  t = s + a
  c = c + merge( ((s - t) + a) , ((a - t) + s) , abs(s) >= abs(a) )
  s = t

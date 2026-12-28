  real(wp), intent(in) :: a
  real(wp), intent(inout) :: s
  real(wp), intent(inout) :: c
  logical, intent(in) :: m
  ! -- internal variables
  real(wp) :: t
  if (m) then
    t = s + a
    c = c + merge( ((s - t) + a) , ((a - t) + s) , abs(s) >= abs(a) )
    s = t
  endif

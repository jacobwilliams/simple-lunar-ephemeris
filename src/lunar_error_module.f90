!> Errors of a [[lunar_series]] against reference positions.
module lunar_error_module

   use lunar_series_module, only: wp, lunar_series

   implicit none
   private

   real(wp), parameter :: deg = 180.0_wp/acos(-1.0_wp)

   !> Error statistics over a set of times.
   type, public :: lunar_errors
      real(wp) :: angle_rms = 0.0_wp     !! rms angle between the positions (deg)
      real(wp) :: angle_max = 0.0_wp     !! largest angle (deg)
      real(wp) :: position_rms = 0.0_wp  !! rms length of the position difference (km)
      real(wp) :: position_max = 0.0_wp  !! largest position difference (km)
   end type lunar_errors

   public :: series_errors
   public :: angle_between

contains

   !> Compare a series with reference positions.
   function series_errors(series, t, x) result(e)
      type(lunar_series), intent(in) :: series
      real(wp), intent(in) :: t(:)     !! Julian centuries from J2000 (TDB)
      real(wp), intent(in) :: x(:, :)  !! reference positions (km), dimension (size(t), 3)
      type(lunar_errors) :: e
      real(wp) :: r(3), ang, dist, ang2, dist2, ang_max, dist_max
      integer :: i
      ang2 = 0.0_wp; dist2 = 0.0_wp; ang_max = 0.0_wp; dist_max = 0.0_wp
      !$omp parallel do private(r, ang, dist) reduction(+:ang2, dist2) reduction(max:ang_max, dist_max)
      do i = 1, size(t)
         r = series%position(t(i))
         ang = angle_between(r, x(i, :))
         dist = norm2(r - x(i, :))
         ang2 = ang2 + ang**2
         dist2 = dist2 + dist**2
         ang_max = max(ang_max, ang)
         dist_max = max(dist_max, dist)
      end do
      !$omp end parallel do
      e = lunar_errors(sqrt(ang2/size(t)), ang_max, sqrt(dist2/size(t)), dist_max)
   end function series_errors

   !> Angle between two vectors (deg), accurate for small angles too.
   pure real(wp) function angle_between(a, b)
      real(wp), intent(in) :: a(3), b(3)
      real(wp) :: c(3)
      c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
      angle_between = atan2(norm2(c), dot_product(a, b))*deg
   end function angle_between

end module lunar_error_module

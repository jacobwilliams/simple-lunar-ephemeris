!> The lunar series model: each axis of the Moon's geocentric position is a
!> sum of sines,
!>
!>     x(t) = sum over m of a(m) * sin(w(m)*t + d(m))
!>
!> where `t` is in Julian centuries (TDB) from J2000. This is the model of
!> D. G. Simpson, "An Alternative Lunar Ephemeris Model for On-Board Flight
!> Software Use", 1999 Flight Mechanics Symposium, NASA GSFC.
module lunar_series_module

   use, intrinsic :: iso_fortran_env, only: wp => real64

   implicit none
   private

   real(wp), parameter, public :: jd_j2000 = 2451545.0_wp        !! J2000 epoch (JD, TDB)
   real(wp), parameter, public :: days_per_century = 36525.0_wp  !! days in a Julian century
   real(wp), parameter, public :: sec_per_century = days_per_century*86400.0_wp !! seconds in a Julian century

   !> Three sine series, one per axis, with the same number of terms each.
   type, public :: lunar_series
      real(wp), allocatable :: a(:, :)  !! amplitudes (km), dimension (terms, 3)
      real(wp), allocatable :: w(:, :)  !! frequencies (rad/century), dimension (terms, 3)
      real(wp), allocatable :: d(:, :)  !! phases (rad), dimension (terms, 3)
   contains
      procedure :: n_terms    !! number of terms per axis
      procedure :: position   !! position at a time
      procedure :: velocity   !! velocity at a time
      procedure :: truncated  !! the series with only its first terms
   end type lunar_series

   public :: wp
   public :: century_from_jd

contains

   !> Julian centuries from J2000 of a Julian date (TDB): the time argument of
   !> the series.
   elemental function century_from_jd(jd) result(t)
      real(wp), intent(in) :: jd  !! Julian date (TDB)
      real(wp) :: t               !! Julian centuries from J2000
      t = (jd - jd_j2000)/days_per_century
   end function century_from_jd

   !> Number of terms per axis.
   pure integer function n_terms(me)
      class(lunar_series), intent(in) :: me
      n_terms = 0
      if (allocated(me%a)) n_terms = size(me%a, 1)
   end function n_terms

   !> Position of the Moon relative to Earth.
   pure function position(me, t) result(r)
      class(lunar_series), intent(in) :: me
      real(wp), intent(in) :: t  !! Julian centuries from J2000 (TDB)
      real(wp) :: r(3)           !! position (km), J2000 equatorial axes
      integer :: k, m
      r = 0.0_wp
      do k = 1, 3
         do m = 1, me%n_terms()
            r(k) = r(k) + me%a(m, k)*sin(me%w(m, k)*t + me%d(m, k))
         end do
      end do
   end function position

   !> Velocity of the Moon relative to Earth: the exact derivative of
   !> [[position]].
   pure function velocity(me, t) result(v)
      class(lunar_series), intent(in) :: me
      real(wp), intent(in) :: t  !! Julian centuries from J2000 (TDB)
      real(wp) :: v(3)           !! velocity (km/s), J2000 equatorial axes
      integer :: k, m
      v = 0.0_wp
      do k = 1, 3
         do m = 1, me%n_terms()
            v(k) = v(k) + me%a(m, k)*me%w(m, k)*cos(me%w(m, k)*t + me%d(m, k))
         end do
      end do
      v = v/sec_per_century
   end function velocity

   !> The series with only its first `n` terms per axis, which are the largest
   !> contributions. A new fit with `n` terms is slightly more accurate.
   pure function truncated(me, n) result(series)
      class(lunar_series), intent(in) :: me
      integer, intent(in) :: n  !! number of terms to keep
      type(lunar_series) :: series
      integer :: k
      k = max(0, min(n, me%n_terms()))
      series%a = me%a(1:k, :)
      series%w = me%w(1:k, :)
      series%d = me%d(1:k, :)
   end function truncated

end module lunar_series_module

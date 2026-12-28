!> A simple lunar ephemeris: the Moon's geocentric position and velocity from
!> a short sine series fitted to JPL's DE440. This module is the library's
!> public interface.
!>
!>     use simple_lunar_ephemeris
!>     type(lunar_series) :: moon
!>     real(wp) :: t, r(3), v(3)
!>     moon = de440_series()
!>     t = century_from_jd(2461405.25_wp)  ! JD, TDB
!>     r = moon%position(t)                ! km
!>     v = moon%velocity(t)                ! km/s
module simple_lunar_ephemeris

   use lunar_series_module, only: wp, lunar_series, century_from_jd, &
                                  jd_j2000, days_per_century, sec_per_century
   use lunar_series_de440, only: de440_series => series
   use lunar_series_simpson, only: simpson_series => series
   use lunar_fit_module, only: fit_series, fit_sines, scan_frequencies, default_w_max
   use lunar_error_module, only: lunar_errors, series_errors, angle_between

   implicit none
   public

end module simple_lunar_ephemeris

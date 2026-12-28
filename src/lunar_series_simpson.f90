!> The series published by D. G. Simpson in 1999 (Eqs. 17 to 19), fitted to
!> DE200 over 2000 to 2100. Kept for comparison.
module lunar_series_simpson

   use lunar_series_module, only: wp, lunar_series

   implicit none
   private

   public :: series

contains

   !> The published coefficients.
   pure function series() result(s)
      type(lunar_series) :: s
      s%a = reshape([ &
         383.0e3_wp, 31.5e3_wp, 10.6e3_wp, 6.2e3_wp, 3.2e3_wp, 2.3e3_wp, 0.8e3_wp, &
         351.0e3_wp, 28.9e3_wp, 13.7e3_wp, 9.7e3_wp, 5.7e3_wp, 2.9e3_wp, 2.1e3_wp, &
         153.2e3_wp, 31.5e3_wp, 12.5e3_wp, 4.2e3_wp, 2.5e3_wp, 3.0e3_wp, 1.8e3_wp], [7, 3])
      s%w = reshape([ &
         8399.685_wp, 70.990_wp, 16728.377_wp, 1185.622_wp, 7143.070_wp, 15613.745_wp, 8467.263_wp, &
         8399.687_wp, 70.997_wp, 8433.466_wp, 16728.380_wp, 1185.667_wp, 7143.058_wp, 15613.755_wp, &
         8399.672_wp, 8433.464_wp, 70.996_wp, 16728.364_wp, 1185.645_wp, 104.881_wp, 8399.116_wp], [7, 3])
      s%d = reshape([ &
         5.381_wp, 6.169_wp, 1.453_wp, 0.481_wp, 5.017_wp, 0.857_wp, 1.010_wp, &
         3.811_wp, 4.596_wp, 4.766_wp, 6.165_wp, 5.164_wp, 0.300_wp, 5.565_wp, &
         3.807_wp, 1.629_wp, 4.595_wp, 6.162_wp, 5.167_wp, 2.555_wp, 6.248_wp], [7, 3])
   end function series

end module lunar_series_simpson

!> Samples the Moon's position from an SPK kernel, with pepper.
module lunar_sampling

   use simple_lunar_ephemeris, only: wp, century_from_jd, jd_j2000
   use pepper_module, only: pepper_instance, pepper_context

   implicit none
   private

   integer, parameter :: moon = 301, earth = 399  !! NAIF ID codes

   public :: sample_moon

contains

   !> Geometric positions of the Moon relative to Earth, in the J2000 frame, at
   !> `n` uniformly spaced times from `jd0` to `jd1`, both included.
   subroutine sample_moon(kernel, jd0, jd1, n, t, x, ok)
      character(len=*), intent(in) :: kernel      !! SPK kernel file
      real(wp), intent(in) :: jd0, jd1            !! first and last times (JD, TDB)
      integer, intent(in) :: n                    !! number of times
      real(wp), allocatable, intent(out) :: t(:)     !! Julian centuries from J2000 (TDB)
      real(wp), allocatable, intent(out) :: x(:, :)  !! positions (km), dimension (n, 3)
      logical, intent(out) :: ok                  !! false if the kernel can't be read or doesn't cover the span

      type(pepper_instance), target :: spice
      type(pepper_context) :: ctx
      real(wp) :: days, state(6), lt
      integer :: i

      allocate (t(n), x(n, 3))
      call spice%furnsh(kernel, in_memory=.true.)
      ok = .not. spice%failed()
      if (.not. ok) return
      ctx = spice%new_context()
      do i = 1, n
         days = (jd0 - jd_j2000) + (jd1 - jd0)*real(i - 1, wp)/real(n - 1, wp)
         call ctx%spkgeo(moon, days*86400.0_wp, 'J2000', earth, state, lt)
         ok = .not. ctx%failed()
         if (.not. ok) return
         t(i) = century_from_jd(jd_j2000 + days)
         x(i, :) = state(1:3)
      end do
   end subroutine sample_moon

end module lunar_sampling

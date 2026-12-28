!> Tests against DE440. Skipped if the kernel has not been downloaded.
program test_de440

   use simple_lunar_ephemeris
   use pepper_module, only: pepper_instance, pepper_context

   implicit none

   character(len=*), parameter :: kernel = 'data/de440s.bsp'
   real(wp), parameter :: jd0 = 2458849.5_wp  !! 2020-01-01
   real(wp), parameter :: jd1 = 2495373.5_wp  !! 2120-01-01

   type(lunar_series) :: new, refit
   real(wp), allocatable :: t(:), x(:, :)
   logical :: found
   integer :: failures = 0

   inquire (file=kernel, exist=found)
   if (.not. found) then
      print '(a)', 'SKIPPED: '//kernel//' not found; run `pixi run get-kernels` to test against DE440'
      stop
   end if

   new = de440_series()

   call sample(2**20)
   call check_errors(new, 0.3356_wp, 0.9830_wp, 'new series')
   call check_errors(simpson_series(), 0.3492_wp, 1.0658_wp, 'paper''s coefficients')

   call sample(2**16)
   refit = fit_series(t, x, new%n_terms())
   call check(all(abs(refit%a - new%a) < 0.01_wp) .and. all(abs(refit%w - new%w) < 1.0e-4_wp) .and. &
              all(abs(refit%d - new%d) < 1.0e-4_wp), 'a new fit reproduces the stored coefficients')

   if (failures > 0) then
      print '(i0, a)', failures, ' failed'
      error stop 1
   end if
   print '(a)', 'All tests passed'

contains

   subroutine check(ok, what)
      logical, intent(in) :: ok
      character(len=*), intent(in) :: what
      print '(a)', merge('pass  ', 'FAIL  ', ok)//what
      if (.not. ok) failures = failures + 1
   end subroutine check

   subroutine check_errors(series, rms, largest, what)
      type(lunar_series), intent(in) :: series
      real(wp), intent(in) :: rms, largest  !! expected angle errors (deg)
      character(len=*), intent(in) :: what
      type(lunar_errors) :: e
      character(len=60) :: found
      e = series_errors(series, t, x)
      write (found, '(f7.4, a, f7.4, a)') e%angle_rms, ' deg rms,', e%angle_max, ' deg maximum'
      call check(abs(e%angle_rms - rms) < 5.0e-4_wp .and. abs(e%angle_max - largest) < 5.0e-4_wp, &
                 'errors of the '//what//':'//trim(found))
   end subroutine check_errors

   !> Sample DE440 at `n` times.
   subroutine sample(n)
      integer, intent(in) :: n
      type(pepper_instance), target :: spice
      type(pepper_context) :: ctx
      real(wp) :: jd, state(6), lt
      integer :: i
      if (allocated(t)) deallocate (t, x)
      allocate (t(n), x(n, 3))
      call spice%furnsh(kernel, in_memory=.true.)
      if (spice%failed()) error stop 'cannot load the kernel'
      ctx = spice%new_context()
      do i = 1, n
         jd = jd0 + (jd1 - jd0)*real(i - 1, wp)/real(n - 1, wp)
         call ctx%spkgeo(301, (jd - jd_j2000)*86400.0_wp, 'J2000', 399, state, lt)
         if (ctx%failed()) error stop 'cannot read the Moon''s position'
         t(i) = century_from_jd(jd)
         x(i, :) = state(1:3)
      end do
   end subroutine sample

end program test_de440

!> Tests that need no kernel.
program test_lunar_series

   use simple_lunar_ephemeris

   implicit none

   integer :: failures = 0

   call test_time()
   call test_reference_program()
   call test_velocity()
   call test_fit_one_sine()
   call test_fit_several_sines()
   call test_fit_close_sines()
   call test_no_false_peaks()
   call test_truncated()
   call test_new_series()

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

   subroutine test_time()
      call check(abs(century_from_jd(2451545.0_wp)) < 1.0e-15_wp .and. &
                 abs(century_from_jd(2488070.0_wp) - 1.0_wp) < 1.0e-15_wp, 'centuries from J2000')
   end subroutine test_time

   !> Positions printed by Simpson's program, references/slunar.f90 (0.1 km).
   subroutine test_reference_program()
      real(wp), parameter :: jd(5) = [2451545.0_wp, 2458849.5_wp, 2461405.25_wp, 2477111.5_wp, 2495373.5_wp]
      real(wp), parameter :: r(3, 5) = reshape([ &
         -291364.4_wp, -266984.9_wp, -76706.4_wp, &
         389602.3_wp, -77062.9_wp, -70594.5_wp, &
         -381433.2_wp, -41636.6_wp, -41480.6_wp, &
         -280425.2_wp, 243600.5_wp, 71476.9_wp, &
         48975.9_wp, -312737.3_wp, -161795.9_wp], [3, 5])
      type(lunar_series) :: paper
      real(wp) :: worst
      integer :: i
      paper = simpson_series()
      worst = 0.0_wp
      do i = 1, 5
         worst = max(worst, maxval(abs(paper%position(century_from_jd(jd(i))) - r(:, i))))
      end do
      call check(worst < 0.051_wp, 'paper''s coefficients match references/slunar.f90')
   end subroutine test_reference_program

   subroutine test_velocity()
      type(lunar_series) :: s
      real(wp) :: t, h, v(3), v_fd(3), worst
      integer :: i
      s = de440_series()
      h = 60.0_wp/sec_per_century
      worst = 0.0_wp
      do i = 0, 100
         t = 0.2_wp + 0.01_wp*i
         v = s%velocity(t)
         v_fd = (s%position(t + h) - s%position(t - h))/120.0_wp
         worst = max(worst, norm2(v - v_fd))
      end do
      call check(worst < 1.0e-6_wp, 'velocity matches finite differences of position')
      call check(norm2(s%velocity(0.5_wp)) > 0.8_wp .and. norm2(s%velocity(0.5_wp)) < 1.2_wp, &
                 'speed is about 1 km/s')
   end subroutine test_velocity

   subroutine times(t)
      real(wp), allocatable, intent(out) :: t(:)
      integer :: i
      t = [(0.2_wp + real(i, wp)/8191.0_wp, i=0, 8191)]
   end subroutine times

   subroutine test_fit_one_sine()
      real(wp), allocatable :: t(:)
      real(wp) :: a(1), w(1), d(1)
      call times(t)
      call fit_sines(t, 1234.5_wp*sin(8399.685_wp*t + 5.381_wp), a, w, d, w_max=10000.0_wp)
      call check(abs(a(1) - 1234.5_wp) < 1.0e-4_wp .and. abs(w(1) - 8399.685_wp) < 1.0e-5_wp .and. &
                 abs(d(1) - 5.381_wp) < 1.0e-5_wp, 'fit recovers one sine')
   end subroutine test_fit_one_sine

   subroutine test_fit_several_sines()
      real(wp), parameter :: a0(3) = [300.0_wp, 30.0_wp, 10.0_wp]
      real(wp), parameter :: w0(3) = [8000.0_wp, 71.0_wp, 5000.0_wp]
      real(wp), parameter :: d0(3) = [1.0_wp, 4.0_wp, 6.0_wp]
      real(wp), allocatable :: t(:), x(:, :)
      type(lunar_series) :: s
      integer :: k, m
      call times(t)
      allocate (x(size(t), 3), source=0.0_wp)
      do k = 1, 3
         do m = 1, 3
            x(:, k) = x(:, k) + k*a0(m)*sin(w0(m)*t + d0(m))
         end do
      end do
      s = fit_series(t, x, 3, w_max=10000.0_wp)
      do k = 1, 3
         call check(all(abs(s%a(:, k)/k - a0) < 1.0e-6_wp*a0) .and. all(abs(s%w(:, k) - w0) < 1.0e-6_wp) .and. &
                    all(abs(s%d(:, k) - d0) < 1.0e-6_wp), 'fit recovers three sines in order, axis '//achar(iachar('W') + k))
      end do
      ! without re-tuning, the terms disturb one another a little
      s = fit_series(t, x, 3, w_max=10000.0_wp, retune=.false.)
      call check(all(abs(s%a(:, 1) - a0) < 0.02_wp*a0) .and. all(abs(s%w(:, 1) - w0) < 0.1_wp) .and. &
                 all(abs(s%d(:, 1) - d0) < 0.05_wp), 'fit without re-tuning recovers them approximately')
   end subroutine test_fit_several_sines

   !> Two frequencies too close for a term-by-term fit, as in the Moon's Z.
   subroutine test_fit_close_sines()
      real(wp), allocatable :: t(:)
      real(wp) :: a(2), w(2), d(2)
      call times(t)
      call fit_sines(t, 100.0_wp*sin(8400.0_wp*t + 1.0_wp) + 20.0_wp*sin(8410.0_wp*t + 2.0_wp), a, w, d, w_max=10000.0_wp)
      call check(all(abs(a - [100.0_wp, 20.0_wp]) < 1.0e-3_wp) .and. &
                 all(abs(w - [8400.0_wp, 8410.0_wp]) < 1.0e-3_wp), 'fit separates two close sines')
   end subroutine test_fit_close_sines

   !> Motion faster than `w_max` must not appear as a peak below it.
   subroutine test_no_false_peaks()
      real(wp), allocatable :: t(:)
      real(wp) :: a(1), w(1), d(1)
      call times(t)
      call fit_sines(t, 100.0_wp*sin(17000.0_wp*t) + 10.0_wp*sin(5000.0_wp*t + 2.0_wp), a, w, d, w_max=10000.0_wp)
      call check(abs(w(1) - 5000.0_wp) < 0.1_wp .and. abs(a(1) - 10.0_wp) < 0.5_wp, &
                 'motion above w_max gives no false peaks')
   end subroutine test_no_false_peaks

   subroutine test_truncated()
      type(lunar_series) :: s, s2
      s = simpson_series()
      s2 = s%truncated(2)
      call check(s2%n_terms() == 2 .and. all(s2%w == s%w(1:2, :)), 'truncated series keeps the first terms')
      s2 = s%truncated(99)
      call check(s2%n_terms() == s%n_terms(), 'truncating beyond the length keeps every term')
   end subroutine test_truncated

   !> The two series describe the same Moon.
   subroutine test_new_series()
      type(lunar_series) :: new, paper
      real(wp) :: t, worst
      integer :: i
      new = de440_series()
      paper = simpson_series()
      worst = 0.0_wp
      do i = 0, 10000
         t = 0.2_wp + 1.0e-4_wp*i
         worst = max(worst, angle_between(new%position(t), paper%position(t)))
      end do
      call check(worst < 1.2_wp, 'new and published series agree within 1.2 deg')
   end subroutine test_new_series

end program test_lunar_series

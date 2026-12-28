!> Fits sums of sines to sampled data, one term at a time.
!>
!> For a fixed frequency w, `a*sin(w*t + d) = s*sin(w*t) + c*cos(w*t)` is
!> linear in s and c, so the best amplitude and phase come from a 2x2
!> least-squares problem and only w has to be searched. Each term is found by
!> a coarse scan of w, refined by a golden-section search, and subtracted
!> before the next term is sought.
module lunar_fit_module

   use lunar_series_module, only: wp, lunar_series

   implicit none
   private

   real(wp), parameter :: pi = acos(-1.0_wp)
   real(wp), parameter :: golden = 0.5_wp*(sqrt(5.0_wp) - 1.0_wp)
   integer, parameter :: n_golden = 36  !! golden-section steps: narrows the bracket by 3e7

   real(wp), parameter, public :: default_w_max = 20000.0_wp  !! default highest frequency (rad/century)

   public :: fit_series
   public :: fit_sines
   public :: scan_frequencies

contains

   !> Fit a [[lunar_series]] to positions at uniformly spaced times.
   function fit_series(t, x, n_terms, w_max) result(series)
      real(wp), intent(in) :: t(:)            !! times (centuries), increasing and uniform
      real(wp), intent(in) :: x(:, :)         !! positions (km), dimension (size(t), 3)
      integer, intent(in) :: n_terms          !! number of terms per axis
      real(wp), intent(in), optional :: w_max !! highest frequency to search (rad/century)
      type(lunar_series) :: series
      integer :: k
      if (size(x, 1) /= size(t) .or. size(x, 2) /= 3) error stop 'fit_series: x must have dimension (size(t), 3)'
      allocate (series%a(n_terms, 3), series%w(n_terms, 3), series%d(n_terms, 3))
      do k = 1, 3
         call fit_sines(t, x(:, k), series%a(:, k), series%w(:, k), series%d(:, k), w_max)
      end do
   end function fit_series

   !> Fit `size(a)` sine terms to one coordinate, in order of decreasing
   !> contribution. Amplitudes are positive and phases are in [0, 2*pi).
   subroutine fit_sines(t, x, a, w, d, w_max)
      real(wp), intent(in) :: t(:)             !! times, increasing and uniform
      real(wp), intent(in) :: x(:)             !! the data at those times
      real(wp), intent(out) :: a(:)            !! amplitudes
      real(wp), intent(out) :: w(:)            !! frequencies (rad per unit of t)
      real(wp), intent(out) :: d(:)            !! phases (rad)
      real(wp), intent(in), optional :: w_max  !! highest frequency to search

      real(wp), allocatable :: r(:), freq(:), amp(:), gain(:)
      real(wp) :: s, c, g, dw
      integer :: m, best

      if (size(x) /= size(t)) error stop 'fit_sines: t and x must have the same size'
      if (size(w) /= size(a) .or. size(d) /= size(a)) error stop 'fit_sines: a, w and d must have the same size'

      r = x
      do m = 1, size(a)
         call scan_frequencies(t, r, freq, amp, gain, w_max)
         dw = freq(1)
         best = maxloc(gain, dim=1)
         w(m) = refine(t, r, freq(best), dw)
         call best_sine(t, r, w(m), s, c, g)
         a(m) = hypot(s, c)
         d(m) = modulo(atan2(c, s), 2.0_wp*pi)
         r = r - (s*sin(w(m)*t) + c*cos(w(m)*t))
      end do
   end subroutine fit_sines

   !> The best-fitting sine at each frequency of a uniform grid, up to `w_max`.
   !>
   !> The spacing is a third of the resolution 2*pi/span of the data, or 2.1
   !> rad/century for 100 years, so no peak falls between two grid points.
   !> Points are skipped where the sampling is finer than `w_max` needs.
   subroutine scan_frequencies(t, x, w, amplitude, gain, w_max)
      real(wp), intent(in) :: t(:)                       !! times, increasing and uniform
      real(wp), intent(in) :: x(:)                       !! the data at those times
      real(wp), allocatable, intent(out) :: w(:)         !! frequencies; `w(1)` is also the spacing
      real(wp), allocatable, intent(out) :: amplitude(:) !! amplitude of the best sine
      real(wp), allocatable, intent(out) :: gain(:)      !! reduction of the sum of squares
      real(wp), intent(in), optional :: w_max            !! highest frequency

      real(wp), allocatable :: ts(:), xs(:)
      real(wp) :: span, dw, top, s, c
      integer :: j, n, stride

      if (size(t) < 3) error stop 'scan_frequencies: at least three points are needed'
      top = default_w_max
      if (present(w_max)) top = w_max
      span = t(size(t)) - t(1)
      dw = 2.0_wp*pi/(3.0_wp*span)
      n = int(top/dw)
      if (n < 1) error stop 'scan_frequencies: w_max is below the resolution of the data'

      ! keep at least 2.5 points per period of w_max (2 is the Nyquist limit)
      stride = max(1, int(2.0_wp*pi/(2.5_wp*top)*real(size(t) - 1, wp)/span))
      ts = t(::stride)
      xs = x(::stride)

      allocate (w(n), amplitude(n), gain(n))
      !$omp parallel do private(s, c) schedule(static)
      do j = 1, n
         w(j) = j*dw
         call best_sine(ts, xs, w(j), s, c, gain(j))
         amplitude(j) = hypot(s, c)
      end do
      !$omp end parallel do
   end subroutine scan_frequencies

   !> Golden-section search for the frequency with the largest gain within `dw`
   !> of `w0`.
   pure function refine(t, x, w0, dw) result(w)
      real(wp), intent(in) :: t(:), x(:), w0, dw
      real(wp) :: w
      real(wp) :: lo, hi, w1, w2, g1, g2, s, c
      integer :: i
      lo = max(w0 - dw, 0.01_wp*dw)
      hi = w0 + dw
      w1 = hi - golden*(hi - lo)
      w2 = lo + golden*(hi - lo)
      call best_sine(t, x, w1, s, c, g1)
      call best_sine(t, x, w2, s, c, g2)
      do i = 1, n_golden
         if (g1 > g2) then
            hi = w2
            w2 = w1
            g2 = g1
            w1 = hi - golden*(hi - lo)
            call best_sine(t, x, w1, s, c, g1)
         else
            lo = w1
            w1 = w2
            g1 = g2
            w2 = lo + golden*(hi - lo)
            call best_sine(t, x, w2, s, c, g2)
         end if
      end do
      w = 0.5_wp*(lo + hi)
   end function refine

   !> Least-squares fit of `s*sin(w*t) + c*cos(w*t)` at a fixed frequency.
   pure subroutine best_sine(t, x, w, s, c, gain)
      real(wp), intent(in) :: t(:), x(:), w
      real(wp), intent(out) :: s, c  !! the coefficients
      real(wp), intent(out) :: gain  !! reduction of the sum of squares
      real(wp) :: sn, cn, ss, cc, sc, xs, xc, det
      integer :: i
      ss = 0.0_wp; cc = 0.0_wp; sc = 0.0_wp; xs = 0.0_wp; xc = 0.0_wp
      do i = 1, size(t)
         sn = sin(w*t(i))
         cn = cos(w*t(i))
         ss = ss + sn*sn
         cc = cc + cn*cn
         sc = sc + sn*cn
         xs = xs + x(i)*sn
         xc = xc + x(i)*cn
      end do
      det = ss*cc - sc*sc
      if (det > 0.0_wp) then
         s = (xs*cc - xc*sc)/det
         c = (xc*ss - xs*sc)/det
         gain = s*xs + c*xc
      else
         s = 0.0_wp; c = 0.0_wp; gain = 0.0_wp
      end if
   end subroutine best_sine

end module lunar_fit_module

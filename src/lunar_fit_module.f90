!> Fits sums of sines to sampled data.
!>
!> For a fixed frequency w, `a*sin(w*t + d) = s*sin(w*t) + c*cos(w*t)` is
!> linear in s and c, so the best amplitude and phase come from a 2x2
!> least-squares problem and only w has to be searched. Each term is found by
!> a coarse scan of w, refined by a golden-section search, and subtracted
!> before the next term is sought. This is the method of Simpson (1999), with
!> a faster search.
!>
!> By default, all the terms found so far are then re-tuned together, by
!> nonlinear least squares, each time a term is added. A term fitted alone is
!> slightly wrong, because it also absorbs part of the terms not found yet;
!> without re-tuning, later terms are spent on correcting that.
module lunar_fit_module

   use, intrinsic :: iso_fortran_env, only: int64
   use lunar_series_module, only: wp, lunar_series

   implicit none
   private

   real(wp), parameter :: pi = acos(-1.0_wp)
   real(wp), parameter :: golden = 0.5_wp*(sqrt(5.0_wp) - 1.0_wp)
   integer, parameter :: n_golden = 36  !! golden-section steps: narrows the bracket by 3e7

   integer, parameter :: n_blocks = 256  !! blocks of points in the re-tuning

   real(wp), parameter, public :: default_w_max = 45000.0_wp  !! default highest frequency (rad/century).
                                                             !! The Moon's terms above it are under 3 km.

   public :: fit_series
   public :: fit_sines
   public :: scan_frequencies

contains

   !> Fit a [[lunar_series]] to positions at uniformly spaced times.
   function fit_series(t, x, n_terms, w_max, retune, history) result(series)
      real(wp), intent(in) :: t(:)             !! times (centuries), increasing and uniform
      real(wp), intent(in) :: x(:, :)          !! positions (km), dimension (size(t), 3)
      integer, intent(in) :: n_terms           !! number of terms per axis
      real(wp), intent(in), optional :: w_max  !! highest frequency to search (rad/century)
      logical, intent(in), optional :: retune  !! re-tune all terms after adding each one (default: true)
      type(lunar_series), allocatable, intent(out), optional :: history(:) !! the fits with 1, 2, ... `n_terms` terms
      type(lunar_series) :: series
      real(wp), dimension(n_terms, n_terms, 3) :: a, w, d
      integer :: k, m
      if (size(x, 1) /= size(t) .or. size(x, 2) /= 3) error stop 'fit_series: x must have dimension (size(t), 3)'
      do k = 1, 3
         call fit_steps(t, x(:, k), a(:, :, k), w(:, :, k), d(:, :, k), w_max, retune)
      end do
      series%a = a(:, n_terms, :)
      series%w = w(:, n_terms, :)
      series%d = d(:, n_terms, :)
      if (present(history)) then
         allocate (history(n_terms))
         do m = 1, n_terms
            history(m)%a = a(:m, m, :)
            history(m)%w = w(:m, m, :)
            history(m)%d = d(:m, m, :)
         end do
      end if
   end function fit_series

   !> Fit `size(a)` sine terms to one coordinate, in the order they are found:
   !> the largest contributions first. Amplitudes are positive and phases are
   !> in [0, 2*pi).
   subroutine fit_sines(t, x, a, w, d, w_max, retune)
      real(wp), intent(in) :: t(:)             !! times, increasing and uniform
      real(wp), intent(in) :: x(:)             !! the data at those times
      real(wp), intent(out) :: a(:)            !! amplitudes
      real(wp), intent(out) :: w(:)            !! frequencies (rad per unit of t)
      real(wp), intent(out) :: d(:)            !! phases (rad)
      real(wp), intent(in), optional :: w_max  !! highest frequency to search
      logical, intent(in), optional :: retune  !! re-tune all terms after adding each one (default: true)
      real(wp), dimension(size(a), size(a)) :: as, ws, ds
      if (size(x) /= size(t)) error stop 'fit_sines: t and x must have the same size'
      if (size(w) /= size(a) .or. size(d) /= size(a)) error stop 'fit_sines: a, w and d must have the same size'
      call fit_steps(t, x, as, ws, ds, w_max, retune)
      a = as(:, size(a))
      w = ws(:, size(a))
      d = ds(:, size(a))
   end subroutine fit_sines

   !> The fits with 1, 2, ... terms: column `m` of the results holds the fit
   !> with `m` terms.
   subroutine fit_steps(t, x, a, w, d, w_max, retune)
      real(wp), intent(in) :: t(:), x(:)
      real(wp), intent(out) :: a(:, :), w(:, :), d(:, :)
      real(wp), intent(in), optional :: w_max
      logical, intent(in), optional :: retune

      real(wp) :: p(3, size(a, 1))  !! s, c and w of each term, with times from the middle of the span
      real(wp), allocatable :: tm(:), r(:), freq(:), amp(:), gain(:)
      real(wp) :: mid, g
      integer :: i, m
      logical :: together

      together = .true.
      if (present(retune)) together = retune
      a = 0.0_wp; w = 0.0_wp; d = 0.0_wp

      ! times from the middle: phase and frequency are then nearly independent
      mid = 0.5_wp*(t(1) + t(size(t)))
      tm = t - mid
      r = x
      do m = 1, size(a, 1)
         call scan_frequencies(tm, r, freq, amp, gain, w_max)
         p(3, m) = refine(tm, r, freq(maxloc(gain, dim=1)), freq(1))
         call best_sine(tm, r, p(3, m), p(1, m), p(2, m), g)
         if (together .and. m > 1) then
            call tune(tm, x, p(:, :m))
            r = x
            do i = 1, m
               r = r - (p(1, i)*sin(p(3, i)*tm) + p(2, i)*cos(p(3, i)*tm))
            end do
         else
            r = r - (p(1, m)*sin(p(3, m)*tm) + p(2, m)*cos(p(3, m)*tm))
         end if
         a(:m, m) = hypot(p(1, :m), p(2, :m))
         w(:m, m) = p(3, :m)
         d(:m, m) = modulo(atan2(p(2, :m), p(1, :m)) - p(3, :m)*mid, 2.0_wp*pi)
      end do
   end subroutine fit_steps

   !> Improve all the terms together: Levenberg-Marquardt least squares on
   !> `sum of p(1,i)*sin(p(3,i)*t) + p(2,i)*cos(p(3,i)*t)`. The sum of squares
   !> never increases.
   subroutine tune(t, x, p)
      real(wp), intent(in) :: t(:), x(:)
      real(wp), intent(inout) :: p(:, :)  !! s, c and w of each term

      integer, parameter :: max_steps = 30
      real(wp), parameter :: converged = 1.0e-13_wp  !! relative change of the sum of squares
      real(wp), dimension(size(p), size(p)) :: h, damped
      real(wp), dimension(size(p)) :: g, scale, dp
      real(wp) :: trial(3, size(p, 2)), f, f_trial, lambda
      integer :: i, j, n, step
      logical :: ok

      n = size(p)
      lambda = 1.0e-6_wp
      call normal_equations(t, x, p, f, h, g)
      do step = 1, max_steps
         ! scale to a unit diagonal, since s, c and w have different sizes
         scale = [(sqrt(h(i, i)), i=1, n)]
         if (any(scale <= 0.0_wp)) return
         do j = 1, n
            h(:, j) = h(:, j)/(scale*scale(j))
         end do
         g = g/scale
         do  ! increase the damping until the step helps
            damped = h
            do i = 1, n
               damped(i, i) = damped(i, i) + lambda
            end do
            call solve(damped, g, dp, ok)
            if (ok) then
               trial = p + reshape(dp/scale, shape(p))
               f_trial = sum_of_squares(t, x, trial)
               if (f_trial <= f) exit
            end if
            lambda = 10.0_wp*lambda
            if (lambda > 1.0e6_wp) return
         end do
         p = trial
         if (f - f_trial <= converged*f) return
         lambda = max(0.1_wp*lambda, 1.0e-14_wp)
         call normal_equations(t, x, p, f, h, g)
      end do
   end subroutine tune

   !> Sum of squares `f`, and the matrix `h` and right-hand side `g` of the
   !> normal equations. The points are handled in blocks, added in a fixed
   !> order so that the result doesn't depend on the number of threads.
   subroutine normal_equations(t, x, p, f, h, g)
      real(wp), intent(in) :: t(:), x(:), p(:, :)
      real(wp), intent(out) :: f, h(:, :), g(:)
      real(wp), allocatable :: hb(:, :, :), gb(:, :), fb(:), jac(:, :), r(:)
      integer :: b, i, k, m, first, last
      allocate (hb(size(p), size(p), n_blocks), gb(size(p), n_blocks), fb(n_blocks))
      !$omp parallel do private(jac, r, i, k, m, first, last)
      do b = 1, n_blocks
         call block_limits(b, size(t), first, last)
         r = x(first:last)
         if (allocated(jac)) deallocate (jac)
         allocate (jac(size(p), last - first + 1))
         do i = 1, last - first + 1
            do m = 1, size(p, 2)
               k = 3*(m - 1)
               jac(k + 1, i) = sin(p(3, m)*t(first + i - 1))
               jac(k + 2, i) = cos(p(3, m)*t(first + i - 1))
               jac(k + 3, i) = t(first + i - 1)*(p(1, m)*jac(k + 2, i) - p(2, m)*jac(k + 1, i))
               r(i) = r(i) - p(1, m)*jac(k + 1, i) - p(2, m)*jac(k + 2, i)
            end do
         end do
         hb(:, :, b) = matmul(jac, transpose(jac))
         gb(:, b) = matmul(jac, r)
         fb(b) = sum(r**2)
      end do
      !$omp end parallel do
      f = sum(fb)
      h = sum(hb, dim=3)
      g = sum(gb, dim=2)
   end subroutine normal_equations

   !> Sum of the squared residuals.
   real(wp) function sum_of_squares(t, x, p) result(f)
      real(wp), intent(in) :: t(:), x(:), p(:, :)
      real(wp) :: fb(n_blocks), r
      integer :: b, i, m, first, last
      !$omp parallel do private(r, i, m, first, last)
      do b = 1, n_blocks
         call block_limits(b, size(t), first, last)
         fb(b) = 0.0_wp
         do i = first, last
            r = x(i)
            do m = 1, size(p, 2)
               r = r - p(1, m)*sin(p(3, m)*t(i)) - p(2, m)*cos(p(3, m)*t(i))
            end do
            fb(b) = fb(b) + r**2
         end do
      end do
      !$omp end parallel do
      f = sum(fb)
   end function sum_of_squares

   !> First and last point of block `b` of `n` points.
   pure subroutine block_limits(b, n, first, last)
      integer, intent(in) :: b, n
      integer, intent(out) :: first, last
      first = int(int(b - 1, int64)*n/n_blocks) + 1
      last = int(int(b, int64)*n/n_blocks)
   end subroutine block_limits

   !> Solve `a*y = b` for a symmetric positive definite `a`, by Cholesky
   !> factorization.
   pure subroutine solve(a, b, y, ok)
      real(wp), intent(inout) :: a(:, :)  !! the matrix; its factor on return
      real(wp), intent(in) :: b(:)
      real(wp), intent(out) :: y(:)
      logical, intent(out) :: ok          !! false if `a` is not positive definite
      real(wp) :: pivot
      integer :: i, j, n
      n = size(b)
      y = 0.0_wp
      ok = .false.
      do j = 1, n
         pivot = a(j, j) - dot_product(a(j, :j - 1), a(j, :j - 1))
         if (.not. pivot > 0.0_wp) return
         a(j, j) = sqrt(pivot)
         do i = j + 1, n
            a(i, j) = (a(i, j) - dot_product(a(i, :j - 1), a(j, :j - 1)))/a(j, j)
         end do
      end do
      do i = 1, n
         y(i) = (b(i) - dot_product(a(i, :i - 1), y(:i - 1)))/a(i, i)
      end do
      do i = n, 1, -1
         y(i) = (y(i) - dot_product(a(i + 1:, i), y(i + 1:)))/a(i, i)
      end do
      ok = .true.
   end subroutine solve

   !> The best-fitting sine at each frequency of a uniform grid, up to `w_max`.
   !>
   !> The spacing is a third of the resolution 2*pi/span of the data, or 2.1
   !> rad/century for 100 years, so no peak falls between two grid points.
   !> Every point is used: skipping some would let motion faster than `w_max`
   !> appear as false peaks at lower frequencies.
   subroutine scan_frequencies(t, x, w, amplitude, gain, w_max)
      real(wp), intent(in) :: t(:)                       !! times, increasing and uniform
      real(wp), intent(in) :: x(:)                       !! the data at those times
      real(wp), allocatable, intent(out) :: w(:)         !! frequencies; `w(1)` is also the spacing
      real(wp), allocatable, intent(out) :: amplitude(:) !! amplitude of the best sine
      real(wp), allocatable, intent(out) :: gain(:)      !! reduction of the sum of squares
      real(wp), intent(in), optional :: w_max            !! highest frequency

      integer, parameter :: block = 16  !! frequencies handled together, for vectorization
      real(wp) :: span, step, dw, top
      integer :: j, n, last

      if (size(t) < 3) error stop 'scan_frequencies: at least three points are needed'
      top = default_w_max
      if (present(w_max)) top = w_max
      span = t(size(t)) - t(1)
      step = span/(size(t) - 1)
      if (any(abs(t(2:) - t(:size(t) - 1) - step) > 1.0e-3_wp*step)) &
         error stop 'scan_frequencies: the times must be uniform'
      if (top*step >= pi) error stop 'scan_frequencies: too few points for w_max'
      dw = 2.0_wp*pi/(3.0_wp*span)
      n = int(top/dw)
      if (n < 1) error stop 'scan_frequencies: w_max is below the resolution of the data'

      allocate (w(n), amplitude(n), gain(n))
      w = [(j*dw, j=1, n)]
      !$omp parallel do private(last) schedule(static)
      do j = 1, n, block
         last = min(n, j + block - 1)
         call best_sines(t(1), step, x, w(j:last), amplitude(j:last), gain(j:last))
      end do
      !$omp end parallel do
   end subroutine scan_frequencies

   !> [[best_sine]] for several frequencies at once and uniform times. The
   !> sines come from a rotation from each time to the next, which is much
   !> faster than calling `sin` and `cos`.
   pure subroutine best_sines(t0, step, x, w, amplitude, gain)
      real(wp), intent(in) :: t0, step           !! first time and time step
      real(wp), intent(in) :: x(:)               !! the data
      real(wp), intent(in) :: w(:)               !! frequencies
      real(wp), intent(out) :: amplitude(:), gain(:)
      real(wp), dimension(size(w)) :: sn, cn, ds, dc, xs, xc, new, s, c, ratio, ss, cc, sc, det
      real(wp) :: n
      integer :: i, j
      n = real(size(x), wp)
      sn = sin(w*t0)
      cn = cos(w*t0)
      ds = sin(w*step)
      dc = cos(w*step)
      xs = 0.0_wp
      xc = 0.0_wp
      do i = 1, size(x)
         do j = 1, size(w)
            xs(j) = xs(j) + x(i)*sn(j)
            xc(j) = xc(j) + x(i)*cn(j)
            new(j) = sn(j)*dc(j) + cn(j)*ds(j)
            cn(j) = cn(j)*dc(j) - sn(j)*ds(j)
            sn(j) = new(j)
         end do
      end do
      ! sums of sin**2, cos**2 and sin*cos over uniform times, in closed form
      ratio = sin(n*w*step)/sin(w*step)
      new = w*(2.0_wp*t0 + (n - 1.0_wp)*step)
      ss = 0.5_wp*(n - ratio*cos(new))
      cc = 0.5_wp*(n + ratio*cos(new))
      sc = 0.5_wp*ratio*sin(new)
      det = ss*cc - sc*sc
      s = (xs*cc - xc*sc)/det
      c = (xc*ss - xs*sc)/det
      amplitude = hypot(s, c)
      gain = s*xs + c*xc
   end subroutine best_sines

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

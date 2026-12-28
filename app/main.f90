!> Fits a lunar series to an SPK kernel, reports its errors, and optionally
!> writes the coefficients as a Fortran module and draws the plots.
program generate

   use, intrinsic :: iso_fortran_env, only: error_unit
   use simple_lunar_ephemeris
   use lunar_sampling, only: sample_moon
   use lunar_writer, only: write_series_module
   use lunar_plots, only: plot_spectrum, plot_yearly_errors, plot_errors_by_terms

   implicit none

   integer, parameter :: n_fit = 2**16    !! points of the fit
   integer, parameter :: n_check = 2**20  !! points of the error statistics

   character(len=:), allocatable :: kernel, start, end, output, plots
   integer :: n_terms
   logical :: retune
   type(lunar_series) :: new, paper
   type(lunar_series), allocatable :: fits(:)
   type(lunar_errors) :: paper_errors
   type(lunar_errors), allocatable :: errors(:)
   real(wp), allocatable :: t(:), x(:, :), t_check(:), x_check(:, :)
   real(wp) :: jd0, jd1
   integer :: i, k
   logical :: ok

   kernel = 'data/de440s.bsp'
   start = '2020-01-01'
   end = '2120-01-01'
   output = ''
   plots = ''
   n_terms = 20
   retune = .true.
   call read_arguments()

   inquire (file=kernel, exist=ok)
   if (.not. ok) call fail('kernel not found: '//kernel//new_line('a')// &
                           'Run `pixi run get-kernels` to download it from NAIF.')
   jd0 = julian_date(start)
   jd1 = julian_date(end)
   if (jd1 - jd0 < 366.0_wp) call fail('--end must be at least a year after --start')

   call sample_moon(kernel, jd0, jd1, n_fit, t, x, ok)
   if (ok) call sample_moon(kernel, jd0, jd1, n_check, t_check, x_check, ok)
   if (.not. ok) call fail('cannot read the Moon''s positions for these dates from '//kernel)

   new = fit_series(t, x, n_terms, retune=retune, history=fits)
   paper = simpson_series()

   allocate (errors(n_terms))
   do i = 1, n_terms
      errors(i) = series_errors(fits(i), t_check, x_check)
   end do
   paper_errors = series_errors(paper, t_check, x_check)

   print '(a)', 'Kernel: '//kernel, 'Span:   '//start//' to '//end//' (TDB)', ''
   print '(a)', 'Axis  Term  Amplitude (km)  Frequency (rad/century)  Phase (rad)'
   do k = 1, 3
      do i = 1, n_terms
         print '(3x, a, i6, f16.3, f25.6, f13.6)', achar(iachar('X') + k - 1), i, new%a(i, k), new%w(i, k), new%d(i, k)
      end do
   end do
   print '(/a)', 'Series      Angle error (deg)     Position error (km)'
   print '(a)', '                rms       max          rms        max'
   do i = 1, n_terms
      print '(i2, a, 2f10.4, 2x, 2f11.1)', i, merge(' term   ', ' terms  ', i == 1), errors(i)
   end do
   print '(a, 2f10.4, 2x, 2f11.1)', 'Paper     ', paper_errors

   if (output /= '') then
      call write_series_module(output, new, errors(n_terms), kernel(scan(kernel, '/\', back=.true.) + 1:), &
                               start//' to '//end, ok)
      if (.not. ok) call fail('cannot write '//output//' (the file name must be a valid Fortran name)')
      print '(/a)', 'Wrote '//output
   end if
   if (plots /= '') then
      call plot_spectrum(plots//'/spectrum.png', t, x, new, ok)
      if (ok) call plot_yearly_errors(plots//'/yearly_errors.png', t_check, x_check, new, paper, ok)
      if (ok) call plot_errors_by_terms(plots//'/errors_by_terms.png', errors, ok)
      if (.not. ok) call fail('cannot write the plots (does the folder '//plots//' exist?)')
      print '(/a)', 'Wrote the plots into '//plots
   end if

contains

   !> Read the command line.
   subroutine read_arguments()
      character(len=:), allocatable :: key, value
      integer :: i, stat
      i = 1
      do while (i <= command_argument_count())
         key = argument(i)
         if (key == '--help' .or. key == '-h') then
            print '(a)', 'Usage: generate [options]', '', &
               '  --kernel FILE     SPK kernel (default: data/de440s.bsp)', &
               '  --start DATE      first date, YYYY-MM-DD (default: 2020-01-01)', &
               '  --end DATE        last date, YYYY-MM-DD (default: 2120-01-01)', &
               '  --terms N         terms per axis (default: 20)', &
               '  --retune yes|no   re-tune all terms after adding each one (default: yes);', &
               '                    "no" is the method of Simpson (1999)', &
               '  --output FILE     write the coefficients as a Fortran module', &
               '  --plots FOLDER    write the plots into an existing folder'
            stop
         end if
         if (i == command_argument_count()) call fail('unknown option, or missing value: '//key)
         value = argument(i + 1)
         select case (key)
         case ('--kernel'); kernel = value
         case ('--start'); start = value
         case ('--end'); end = value
         case ('--output'); output = value
         case ('--plots'); plots = value
         case ('--retune')
            if (value /= 'yes' .and. value /= 'no') call fail('--retune must be yes or no')
            retune = value == 'yes'
         case ('--terms')
            read (value, *, iostat=stat) n_terms
            if (stat /= 0 .or. n_terms < 1) call fail('--terms must be a positive integer')
         case default
            call fail('unknown option: '//key)
         end select
         i = i + 2
      end do
   end subroutine read_arguments

   !> One command-line argument.
   function argument(i) result(s)
      integer, intent(in) :: i
      character(len=:), allocatable :: s
      integer :: n
      call get_command_argument(i, length=n)
      allocate (character(len=n) :: s)
      call get_command_argument(i, s)
   end function argument

   !> Julian date at 0h of a Gregorian date, YYYY-MM-DD.
   real(wp) function julian_date(date)
      character(len=*), intent(in) :: date
      integer, parameter :: days(12) = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
      integer :: y, m, d, a, stat, last
      stat = 1
      if (len(date) == 10) then
         if (date(5:5) == '-' .and. date(8:8) == '-') read (date, '(i4, 1x, i2, 1x, i2)', iostat=stat) y, m, d
      end if
      if (stat == 0) then
         if (m < 1 .or. m > 12) stat = 1
      end if
      if (stat == 0) then
         last = days(m)
         if (m == 2 .and. (mod(y, 400) == 0 .or. (mod(y, 4) == 0 .and. mod(y, 100) /= 0))) last = 29
         if (d < 1 .or. d > last) stat = 1
      end if
      if (stat /= 0) call fail('not a date (YYYY-MM-DD): '//date)
      ! Fliegel and Van Flandern (1968): Julian day number at noon
      a = (m - 14)/12
      julian_date = real(d - 32075 + 1461*(y + 4800 + a)/4 + 367*(m - 2 - 12*a)/12 &
                         - 3*((y + 4900 + a)/100)/4, wp) - 0.5_wp
   end function julian_date

   !> Print an error message and stop.
   subroutine fail(message)
      character(len=*), intent(in) :: message
      write (error_unit, '(a)') 'generate: '//message
      stop 1, quiet=.true.
   end subroutine fail

end program generate

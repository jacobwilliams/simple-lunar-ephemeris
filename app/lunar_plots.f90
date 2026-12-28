!> The plots of the README, with fplotlib.
module lunar_plots

   use simple_lunar_ephemeris, only: wp, lunar_series, lunar_errors, scan_frequencies, angle_between
   use fplotlib, only: figure, subplot, plot, semilogy, scatter, title, xlabel, ylabel, xlim, ylim, &
                       grid, legend, spines, xticks, set_yscale, tight_layout, savefig, status_t

   implicit none
   private

   character(len=*), parameter :: blue = '#257de0', orange = '#f47230', light = '#e4e4e4'

   public :: plot_spectrum, plot_yearly_errors, plot_errors_by_terms

contains

   !> Amplitude spectrum of each axis, with the fitted terms marked.
   subroutine plot_spectrum(file, t, x, series, ok)
      character(len=*), intent(in) :: file
      real(wp), intent(in) :: t(:)               !! times of the fit
      real(wp), intent(in) :: x(:, :)            !! positions of the fit (km)
      type(lunar_series), intent(in) :: series   !! the fit
      logical, intent(out) :: ok
      character(len=1), parameter :: axis(3) = ['X', 'Y', 'Z']
      real(wp), parameter :: two_pi = 2.0_wp*acos(-1.0_wp)
      real(wp), allocatable :: window(:), w(:), amplitude(:), gain(:)
      character(len=5), allocatable :: labels(:)
      real(wp) :: top
      integer :: i, k

      ! A Hann window narrows the skirts of the peaks. Its mean is 1/2, hence
      ! the factor of 2.
      window = 2.0_wp*0.5_wp*(1.0_wp - cos(two_pi*(t - t(1))/(t(size(t)) - t(1))))

      ! show a little more than the range of the fitted terms
      top = 1.08_wp*maxval(series%w)
      allocate (labels(0:int(top/5000.0_wp)))
      do i = 0, ubound(labels, 1)
         write (labels(i), '(i0)') 5000*i
      end do

      call figure(figsize=[8.0_wp, 7.5_wp])
      do k = 1, 3
         call scan_frequencies(t, x(:, k)*window, w, amplitude, gain)
         call subplot(3, 1, k)
         call semilogy(w, amplitude, color=blue, lw=1.0_wp, label='DE440 spectrum')
         call scatter(series%w(:, k), series%a(:, k), s=22.0_wp, c=orange, label='Fitted terms')
         call title(axis(k), loc='left')
         call ylabel('Amplitude (km)')
         call xlim(-0.015_wp*top, top)
         call ylim(1.0_wp, 2.0e6_wp)
         call xticks([(5000.0_wp*i, i=0, ubound(labels, 1))], labels)
         call recede()
         if (k == 1) call legend(loc='upper right', ncol=2, frameon=.false.)
      end do
      call xlabel('Frequency (rad/century)')
      call save(file, ok)
   end subroutine plot_spectrum

   !> Largest angle error in each year, for two series.
   subroutine plot_yearly_errors(file, t, x, new, paper, ok)
      character(len=*), intent(in) :: file
      real(wp), intent(in) :: t(:)                   !! times
      real(wp), intent(in) :: x(:, :)                !! reference positions (km)
      type(lunar_series), intent(in) :: new, paper   !! the series to compare
      logical, intent(out) :: ok
      real(wp), allocatable :: year(:), e_new(:), e_paper(:)
      integer :: i, b, n

      n = max(1, nint(100.0_wp*(t(size(t)) - t(1))))
      allocate (e_new(n), e_paper(n), source=0.0_wp)
      year = [(2000.0_wp + 100.0_wp*t(1) + real(i, wp) - 0.5_wp, i=1, n)]
      do i = 1, size(t)
         b = min(n, int(100.0_wp*(t(i) - t(1))) + 1)
         e_new(b) = max(e_new(b), angle_between(new%position(t(i)), x(i, :)))
         e_paper(b) = max(e_paper(b), angle_between(paper%position(t(i)), x(i, :)))
      end do

      call figure(figsize=[8.0_wp, 4.0_wp])
      call plot(year, e_paper, color=orange, lw=1.5_wp, label='Paper''s coefficients')
      call plot(year, e_new, color=blue, lw=1.5_wp, label='New fit')
      call title('Largest angle error in each year', loc='left')
      call xlabel('Year')
      call ylabel('Error (deg)')
      call ylim(0.0_wp, 1.3_wp*max(maxval(e_new), maxval(e_paper)))
      call recede()
      call legend(loc='upper left', ncol=2, frameon=.false.)
      call save(file, ok)
   end subroutine plot_yearly_errors

   !> Error against the number of terms per axis.
   subroutine plot_errors_by_terms(file, errors, ok)
      character(len=*), intent(in) :: file
      type(lunar_errors), intent(in) :: errors(:)  !! errors with 1, 2, ... terms
      logical, intent(out) :: ok
      real(wp), allocatable :: n(:)
      integer :: i
      n = [(real(i, wp), i=1, size(errors))]
      call figure(figsize=[8.0_wp, 4.0_wp])
      call plot(n, errors%angle_max, color=orange, lw=2.0_wp, marker='o', markersize=6.0_wp, label='Maximum')
      call plot(n, errors%angle_rms, color=blue, lw=2.0_wp, marker='o', markersize=6.0_wp, label='rms')
      call title('Angle error by number of terms', loc='left')
      call xlabel('Terms per axis')
      call ylabel('Error (deg)')
      call set_yscale('log')
      if (size(errors) <= 20) call xticks(n)
      call recede()
      call legend(loc='upper right', frameon=.false.)
      call save(file, ok)
   end subroutine plot_errors_by_terms

   !> A light horizontal grid and no box around the plot.
   subroutine recede()
      call grid(.true., axis='y', color=light, lw=0.8_wp)
      call spines(right=.false., top=.false.)
   end subroutine recede

   !> Fit the labels into the figure and write it.
   subroutine save(file, ok)
      character(len=*), intent(in) :: file
      logical, intent(out) :: ok
      type(status_t) :: status
      call tight_layout()
      call savefig(file, dpi=150.0_wp, status=status)
      ok = status%code == 0
   end subroutine save

end module lunar_plots

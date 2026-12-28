module simple_lunar_ephemeris
  implicit none
  private

  public :: say_hello
contains
  subroutine say_hello
    print *, "Hello, simple-lunar-ephemeris!"
  end subroutine say_hello
end module simple_lunar_ephemeris

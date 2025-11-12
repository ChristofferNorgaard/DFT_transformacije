module ft
    implicit none
    real(8), parameter :: PI = 4.d0*DATAN(1.D0)

contains

    function dft(f_n, N) result(f_k)
        implicit none
        integer, intent(in) :: N
        real(8), intent(in) :: f_n(N)
        complex(kind=8) :: f_k(N)
        integer :: kk, nn
        complex(kind=8), parameter :: i_unit = (0.0d0, 1.0d0)
        f_k = (0.0d0, 0.0d0)

        do kk = 0, N-1
            do nn = 0, N-1
                f_k(kk+1) = f_k(kk+1) + f_n(nn+1) * exp(-2.0d0*PI*i_unit*nn*kk/N)
            end do
        end do
    end function dft

    function idft(f_k, N) result(f_n)
        ! Inverse DFT
        implicit none
        integer, intent(in) :: N
        complex(kind=8), intent(in) :: f_k(N)
        complex(kind=8) :: f_n(N)
        integer :: kk, nn
        complex(kind=8), parameter :: i_unit = (0.0d0, 1.0d0)
        
        ! Initialize output array to zero
        f_n = (0.0d0, 0.0d0)
        
        ! Compute inverse DFT
        do nn = 0, N-1
            do kk = 0, N-1
                f_n(nn+1) = f_n(nn+1) + f_k(kk+1) * exp(2.0d0*PI*i_unit*nn*kk/N)
            end do
        end do
        
        ! Normalize
        f_n = f_n / N
        
    end function idft

    subroutine gaussian_distribution(x, y, N, mu, sigma)
        implicit none
        integer, intent(in) :: N
        real(8), intent(out) :: x(N), y(N)
        real(8), intent(in) :: mu, sigma
        integer :: i
        real(8) :: xmin, xmax, dx
        
        xmin = mu - 4.0d0*sigma
        xmax = mu + 4.0d0*sigma
        dx = (xmax - xmin) / (N - 1)
        
        do i = 1, N
            x(i) = xmin + (i-1)*dx
            y(i) = exp(-0.5d0*((x(i)-mu)/sigma)**2) / (sigma*sqrt(2.0d0*PI))
        end do
    end subroutine gaussian_distribution

    subroutine periodic_gaussian(x, y, N, mu, sigma, L)
        ! Make Gaussian periodic by summing shifted copies
        implicit none
        integer, intent(in) :: N
        real(8), intent(out) :: x(N), y(N)
        real(8), intent(in) :: mu, sigma, L
        integer :: i, m
        real(8) :: dx
        
        dx = L / N
        
        do i = 1, N
            x(i) = (i-1)*dx
            y(i) = 0.0d0
            ! Sum over periodic images
            do m = -3, 3
                y(i) = y(i) + exp(-0.5d0*((x(i)-mu-m*L)/sigma)**2) / (sigma*sqrt(2.0d0*PI))
            end do
        end do

    end subroutine periodic_gaussian

    subroutine mixed_frequencies(x, y, N, L, freqs, amplitudes, nfreq, periodic)
        implicit none
        integer, intent(in) :: N, nfreq
        real(8), intent(out) :: x(N), y(N)
        real(8), intent(in) :: L, freqs(nfreq), amplitudes(nfreq)
        logical, intent(in) :: periodic
        integer :: i, j
        real(8) :: dx, omega
        
        dx = L / N
        
        do i = 1, N
            x(i) = (i-1)*dx
            y(i) = 0.0d0
            do j = 1, nfreq
                if (periodic) then
                    ! Frequencies are multiples of fundamental
                    omega = 2.0d0*PI*freqs(j)/L
                else
                    ! Arbitrary frequencies
                    omega = 2.0d0*PI*freqs(j)
                end if
                y(i) = y(i) + amplitudes(j)*cos(omega*x(i))
            end do
        end do
    end subroutine mixed_frequencies

    subroutine write_real_data(filename, x, y, N)
        implicit none
        character(len=*), intent(in) :: filename
        integer, intent(in) :: N
        real(8), intent(in) :: x(N), y(N)
        integer :: i
        
        open(unit=10, file=filename, status='replace')
        do i = 1, N
            write(10, *) x(i), y(i)
        end do
        close(10)
    end subroutine write_real_data

    subroutine write_complex_data(filename, k, f_k, N)
        implicit none
        character(len=*), intent(in) :: filename
        integer, intent(in) :: N
        real(8), intent(in) :: k(N)
        complex(kind=8), intent(in) :: f_k(N)
        integer :: i
        
        open(unit=10, file=filename, status='replace')
        do i = 1, N
            write(10, *) k(i), abs(f_k(i)), real(f_k(i)), aimag(f_k(i))
        end do
        close(10)
    end subroutine write_complex_data

    subroutine write_timing_data(filename, N_values, times, npoints)
        implicit none
        character(len=*), intent(in) :: filename
        integer, intent(in) :: npoints
        integer, intent(in) :: N_values(npoints)
        real(8), intent(in) :: times(npoints)
        integer :: i
        
        open(unit=10, file=filename, status='replace')
        do i = 1, npoints
            write(10, *) N_values(i), times(i)
        end do
        close(10)
    end subroutine write_timing_data

end module ft 

program dft_test 
    use ft 
    implicit none
    integer :: N, i, nfreq, npoints, j
    real(8), allocatable :: x(:), y(:), k_vals(:), y_reconstructed(:)
    complex(kind=8), allocatable :: f_k(:), f_n_back(:)
    real(8) :: mu, sigma, L, error
    real(8), allocatable :: freqs(:), amplitudes(:)
    integer, allocatable :: N_values(:)
    real(8), allocatable :: times(:)
    real(8) :: t_start, t_end

    ! ========================================
    ! Test: Nyquist-Shannon Sampling Theorem
    ! ========================================
    print *, "Test: Nyquist-Shannon Sampling Theorem"

    ! First run: cos(x) sampled correctly, cos(2x) undersampled
    N = 10
    L = 2.0d0*PI
    allocate(x(N), y(N), f_k(N), k_vals(N))

    do i = 1, N
        x(i) = (i-1)*L/N
        y(i) = cos(x(i)) + cos(10.0d0*x(i))
    end do
    call write_real_data('nyquist_undersample.dat', x, y, N)

    f_k = dft(y, N)
    f_k = f_k / N
    do i = 1, N
        k_vals(i) = real(i-1, 8)
    end do
    call write_complex_data('nyquist_undersample_dft.dat', k_vals, f_k, N)
    deallocate(x, y, f_k, k_vals)

    ! Second run: both frequencies sampled correctly
    N = 20
    allocate(x(N), y(N), f_k(N), k_vals(N))

    do i = 1, N
        x(i) = (i-1)*L/N
        y(i) = cos(x(i)) + cos(10.0d0*x(i))
    end do
    call write_real_data('nyquist_correct.dat', x, y, N)

    f_k = dft(y, N)
    f_k = f_k / N
    do i = 1, N
        k_vals(i) = real(i-1, 8)
    end do
    call write_complex_data('nyquist_correct_dft.dat', k_vals, f_k, N)
    deallocate(x, y, f_k, k_vals)

    print *, "  Data written"
    print *, ""
end program dft_test

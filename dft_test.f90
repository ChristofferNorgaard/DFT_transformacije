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
    
    print *, "=== DFT Analysis Program ==="
    print *, ""
    
    ! ========================================
    ! Test 1: Gaussian distribution (non-periodic)
    ! ========================================
    print *, "Test 1: Gaussian distribution (non-periodic)"
    N = 256
    mu = 0.0d0
    sigma = 1.0d0
    
    allocate(x(N), y(N), f_k(N), k_vals(N), f_n_back(N), y_reconstructed(N))
    
    call gaussian_distribution(x, y, N, mu, sigma)
    call write_real_data('gaussian_input.dat', x, y, N)
    
    f_k = dft(y, N)
    do i = 1, N
        k_vals(i) = real(i-1, 8)
    end do
    call write_complex_data('gaussian_dft.dat', k_vals, f_k, N)
    
    ! Inverse transform
    f_n_back = idft(f_k, N)
    do i = 1, N
        y_reconstructed(i) = real(f_n_back(i))
    end do
    call write_real_data('gaussian_reconstructed.dat', x, y_reconstructed, N)
    
    ! Calculate error
    error = 0.0d0
    do i = 1, N
        error = error + (y(i) - y_reconstructed(i))**2
    end do
    error = sqrt(error/N)
    print *, "  RMS reconstruction error:", error
    print *, ""
    
    deallocate(x, y, f_k, k_vals, f_n_back, y_reconstructed)
    
    ! ========================================
    ! Test 2: Periodic Gaussian
    ! ========================================
    print *, "Test 2: Periodic Gaussian"
    N = 256
    mu = 5.0d0
    sigma = 1.0d0
    L = 10.0d0
    
    allocate(x(N), y(N), f_k(N), k_vals(N))
    
    call periodic_gaussian(x, y, N, mu, sigma, L)
    call write_real_data('periodic_gaussian_input.dat', x, y, N)
    
    f_k = dft(y, N)
    do i = 1, N
        k_vals(i) = real(i-1, 8)
    end do
    call write_complex_data('periodic_gaussian_dft.dat', k_vals, f_k, N)
    print *, "  Data written"
    print *, ""
    
    deallocate(x, y, f_k, k_vals)
    
    ! ========================================
    ! Test 3: Periodic frequencies
    ! ========================================
    print *, "Test 3: Mixed frequencies (periodic)"
    N = 256
    L = 10.0d0
    nfreq = 3
    
    allocate(x(N), y(N), f_k(N), k_vals(N), freqs(nfreq), amplitudes(nfreq))
    
    freqs = [1.0d0, 3.0d0, 5.0d0]  ! Multiples of fundamental
    amplitudes = [1.0d0, 0.5d0, 0.3d0]
    
    call mixed_frequencies(x, y, N, L, freqs, amplitudes, nfreq, .true.)
    call write_real_data('periodic_mix_input.dat', x, y, N)
    
    f_k = dft(y, N)
    do i = 1, N
        k_vals(i) = real(i-1, 8)
    end do
    call write_complex_data('periodic_mix_dft.dat', k_vals, f_k, N)
    print *, "  Data written"
    print *, ""
    
    deallocate(x, y, f_k, k_vals, freqs, amplitudes)
    
    ! ========================================
    ! Test 4: Non-periodic frequencies
    ! ========================================
    print *, "Test 4: Mixed frequencies (non-periodic)"
    N = 256
    L = 10.0d0
    nfreq = 3
    
    allocate(x(N), y(N), f_k(N), k_vals(N), freqs(nfreq), amplitudes(nfreq))
    
    freqs = [1.5d0, 3.7d0, 5.2d0]  ! Non-multiples
    amplitudes = [1.0d0, 0.5d0, 0.3d0]
    
    call mixed_frequencies(x, y, N, L, freqs, amplitudes, nfreq, .false.)
    call write_real_data('nonperiodic_mix_input.dat', x, y, N)
    
    f_k = dft(y, N)
    do i = 1, N
        k_vals(i) = real(i-1, 8)
    end do
    call write_complex_data('nonperiodic_mix_dft.dat', k_vals, f_k, N)
    print *, "  Data written"
    print *, ""
    
    deallocate(x, y, f_k, k_vals, freqs, amplitudes)
    
    ! ========================================
    ! Test 5: Aliasing (frequencies above Nyquist)
    ! ========================================
    print *, "Test 5: Aliasing - frequencies above Nyquist"
    N = 64
    L = 10.0d0
    nfreq = 4
    
    allocate(x(N), y(N), f_k(N), k_vals(N), freqs(nfreq), amplitudes(nfreq))
    
    ! Nyquist frequency is N/(2*L) = 64/(2*10) = 3.2 Hz
    freqs = [1.0d0, 2.0d0, 5.0d0, 8.0d0]  ! Last two above Nyquist
    amplitudes = [1.0d0, 0.7d0, 0.5d0, 0.3d0]
    
    call mixed_frequencies(x, y, N, L, freqs, amplitudes, nfreq, .false.)
    call write_real_data('aliasing_input.dat', x, y, N)
    
    f_k = dft(y, N)
    do i = 1, N
        k_vals(i) = real(i-1, 8)
    end do
    call write_complex_data('aliasing_dft.dat', k_vals, f_k, N)
    print *, "  Nyquist frequency:", N/(2.0d0*L), "Hz"
    print *, "  Frequencies used:", freqs
    print *, "  Data written"
    print *, ""
    
    deallocate(x, y, f_k, k_vals, freqs, amplitudes)
    
    ! ========================================
    ! Test 6: Timing analysis
    ! ========================================
    print *, "Test 6: Timing analysis"
    npoints = 8
    allocate(N_values(npoints), times(npoints))
    
    N_values = [16, 32, 64, 128, 256, 512, 1024, 2048]
    
    do j = 1, npoints
        N = N_values(j)
        allocate(x(N), y(N), f_k(N))
        
        ! Create simple test signal
        call gaussian_distribution(x, y, N, 0.0d0, 1.0d0)
        
        ! Time the DFT
        call cpu_time(t_start)
        f_k = dft(y, N)
        call cpu_time(t_end)
        
        times(j) = t_end - t_start
        print *, "  N =", N, "  Time:", times(j), "seconds"
        
        deallocate(x, y, f_k)
    end do
    
    call write_timing_data('timing.dat', N_values, times, npoints)
    print *, ""
    
    deallocate(N_values, times)
   
    ! ========================================
    ! Test 7: Cosinus 
    ! ========================================
    print *, "Test 6: Timing analysis"
    npoints = 100
    allocate(y(npoints), times(npoints))

    y = (/(cos(real(i*PI)/10), i=1,100, 1)/)
    f_k = dft(y, npoints)
    print *, f_k
    print *, "=== All tests completed ==="
    print *, "Run: gnuplot plot_all.gnu"

end program dft_test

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
    recursive function fft(f_n, N) result(f_k)
        implicit none
        integer, intent(in) :: N
        complex(kind=8), intent(in) :: f_n(N)
        complex(kind=8) :: f_k(N)
        complex(kind=8), allocatable :: f_even(:), f_odd(:), FF_even(:), FF_odd(:)
        complex(kind=8), parameter :: i_unit = (0.0d0, 1.0d0)
        complex(kind=8) :: w
        integer :: k, half_N
        
        ! Base case: if N=1, return input
        if (N == 1) then
            f_k(1) = f_n(1)
            return
        end if
        
        ! N must be power of 2
        if (mod(N, 2) /= 0) then
            print *, "Error: FFT requires N to be a power of 2"
            stop
        end if
        
        half_N = N / 2
        
        ! Allocate arrays for even and odd indices
        allocate(f_even(half_N), f_odd(half_N))
        allocate(FF_even(half_N), FF_odd(half_N))
        
        ! Split into even and odd indices
        do k = 1, half_N
            f_even(k) = f_n(2*k - 1)
            f_odd(k) = f_n(2*k)
        end do
        
        ! Recursive FFT calls
        FF_even = fft(f_even, half_N)
        FF_odd = fft(f_odd, half_N)
        
        ! Combine results
        do k = 1, half_N
            w = exp(-2.0d0*PI*i_unit*(k-1)/N)
            f_k(k) = FF_even(k) + w * FF_odd(k)
            f_k(k + half_N) = FF_even(k) - w * FF_odd(k)
        end do
        
        deallocate(f_even, f_odd, FF_even, FF_odd)
        
    end function fft

    recursive function ifft(f_k, N) result(f_n)
        implicit none
        integer, intent(in) :: N
        complex(kind=8), intent(in) :: f_k(N)
        complex(kind=8) :: f_n(N)
        complex(kind=8), allocatable :: f_even(:), f_odd(:), FF_even(:), FF_odd(:)
        complex(kind=8), parameter :: i_unit = (0.0d0, 1.0d0)
        complex(kind=8) :: w
        integer :: k, half_N
        
        ! Base case: if N=1, return input normalized
        if (N == 1) then
            f_n(1) = f_k(1)
            return
        end if
        
        ! N must be power of 2
        if (mod(N, 2) /= 0) then
            print *, "Error: IFFT requires N to be a power of 2"
            stop
        end if
        
        half_N = N / 2
        
        ! Allocate arrays for even and odd indices
        allocate(f_even(half_N), f_odd(half_N))
        allocate(FF_even(half_N), FF_odd(half_N))
        
        ! Split into even and odd indices
        do k = 1, half_N
            f_even(k) = f_k(2*k - 1)
            f_odd(k) = f_k(2*k)
        end do
        
        ! Recursive IFFT calls
        FF_even = ifft(f_even, half_N)
        FF_odd = ifft(f_odd, half_N)
        
        ! Combine results (note positive sign in exponential)
        do k = 1, half_N
            w = exp(2.0d0*PI*i_unit*(k-1)/N)
            f_n(k) = FF_even(k) + w * FF_odd(k)
            f_n(k + half_N) = FF_even(k) - w * FF_odd(k)
        end do
        
        ! Normalize only at the top level
        if (N == size(f_k)) then
            f_n = f_n / N
        end if
        
        deallocate(f_even, f_odd, FF_even, FF_odd)
        
    end function ifft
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
    integer :: nruns
    real(8) :: t1, t2, max_error
    real(8), allocatable :: times_fft(:), errors(:), dft_times(:), dft_times_std(:)
    real(8), allocatable :: fft_times(:), fft_times_std(:), fft_runs_times(:)
    complex(kind=8), allocatable :: f_k_dft(:), f_k_fft(:)

    ! ========================================
    ! Test: FFT vs DFT Benchmark with Error Analysis
    ! ========================================
    print *, "Test: FFT vs DFT Benchmark"

    npoints = 10
    allocate(N_values(npoints), times(npoints))
    allocate(times_fft(npoints), errors(npoints), dft_times(npoints))
    allocate(fft_times(npoints), dft_times_std(npoints), fft_times_std(npoints))

    ! Only powers of 2 for FFT
    N_values = [16, 32, 64, 128, 256, 512, 1024, 2048, 4096, 8192]
    nruns = 50  ! Multiple runs for better timing estimates

    allocate(fft_runs_times(nruns))
    print *, "Running benchmarks (", nruns, "runs per size)..."
    print *, ""

    do j = 1, npoints
        N = N_values(j)
        allocate(x(N), y(N), f_k(N), f_k_dft(N), f_k_fft(N))
        
        ! Create test signal
        call gaussian_distribution(x, y, N, 0.0d0, 1.0d0)
        
        ! Convert to complex for FFT
        do i = 1, N
            f_k(i) = cmplx(y(i), 0.0d0, kind=8)
        end do
        
        ! Benchmark DFT (average over multiple runs)
        dft_times(j) = 0.0d0
        do i = 1, nruns
            call cpu_time(t1)
            f_k_dft = dft(y, N)
            call cpu_time(t2)
            dft_times(j) = dft_times(j) + (t2 - t1)
            fft_runs_times(i) = (t2 - t1)
        end do
        dft_times(j) = dft_times(j) / nruns
        dft_times_std(j) = SQRT( SUM((fft_runs_times - dft_times(j))**2) / REAL(SIZE(fft_runs_times)) )
        
        ! Benchmark FFT (average over multiple runs)
        fft_times(j) = 0.0d0
        do i = 1, nruns
            call cpu_time(t1)
            f_k_fft = fft(f_k, N)
            call cpu_time(t2)
            fft_times(j) = fft_times(j) + (t2 - t1)
            fft_runs_times(i) = (t2 - t1)
        end do
        fft_times(j) = fft_times(j) / nruns
        fft_times_std(j) = SQRT( SUM((fft_runs_times - fft_times(j))**2) / REAL(SIZE(fft_runs_times)) )
        
        ! Calculate maximum absolute error between DFT and FFT
        max_error = 0.0d0
        do i = 1, N
            max_error = max(max_error, abs(f_k_dft(i) - f_k_fft(i)))
        end do
        errors(j) = max_error
        
        print *, "N =", N
        print *, "  DFT time:", dft_times(j), "s"
        print *, "  DFT time std:", dft_times_std(j), "s"
        print *, "  FFT time:", fft_times(j), "s"
        print *, "  FFT time std:", fft_times_std(j), "s"
        print *, "  Speedup:", dft_times(j)/fft_times(j), "x"
        print *, "  Max error:", max_error
        print *, ""
        
        deallocate(x, y, f_k, f_k_dft, f_k_fft)
    end do

    ! Write LaTeX table
    open(unit=20, file='benchmark_table.tex', status='replace')
    write(20, '(A)') '\begin{table}[h]'
    write(20, '(A)') '\centering'
    write(20, '(A)') '\begin{tabular}{|r|r|r|r|r|}'
    write(20, '(A)') '\hline'
    write(20, '(A)') '$N$ & DFT čas (s) & FFT čas (s) & Pohitritev & Maks. napaka \\'
    write(20, '(A)') '\hline'

    do j = 1, npoints
        write(20, '(I6, A, ES10.3, A, ES10.3,A, ES10.3, A, ES10.3,A, F8.2, A, ES10.3, A)') &
            N_values(j), ' & ', dft_times(j), ' $\pm$ ', dft_times_std(j), ' & ', fft_times(j), ' $\pm$ ', fft_times_std(j), &
            ' & ', dft_times(j)/fft_times(j), ' & ', errors(j), ' \\'
    end do

    write(20, '(A)') '\hline'
    write(20, '(A)') '\end{tabular}'
    write(20, '(A)') '\caption{Primerjava hitrosti DFT in FFT algoritmov z oceno napake}'
    write(20, '(A)') '\label{tab:benchmark}'
    write(20, '(A)') '\end{table}'
    close(20)

    print *, "LaTeX table written to benchmark_table.tex"
    print *, ""

    deallocate(N_values, times, times_fft, errors, dft_times, fft_times) 
end program dft_test

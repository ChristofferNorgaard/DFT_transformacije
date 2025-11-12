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

module wav_io
    implicit none
    
contains
    subroutine read_wav_file(filename, samples, N, sample_rate, num_channels, success)
        implicit none
        character(len=*), intent(in) :: filename
        real(8), allocatable, intent(out) :: samples(:)
        integer, intent(out) :: N, sample_rate, num_channels
        logical, intent(out) :: success
        
        integer :: ios, i, total_samples
        character(len=1) :: b
        character(len=4) :: c
        integer :: pos
        integer(kind=2) :: w
        integer(kind=2), allocatable :: raw_samples(:)
        integer :: chunk_size
        
        success = .false.
        
        ! Open file as binary stream
        open(unit=30, file=trim(filename), status='old', access='stream', &
             form='unformatted', iostat=ios)
        if (ios /= 0) then
            print *, "Error: Cannot open file ", trim(filename)
            return
        end if
        
        ! Search for "data" chunk by reading byte by byte
        pos = 0
        c = '    '
        do while (.true.)
            read(30, iostat=ios) b
            if (ios /= 0) then
                print *, "Error: 'data' chunk not found"
                close(30)
                return
            end if
            
            if (pos < 4) then
                c(pos+1:pos+1) = b
            else
                c(1:3) = c(2:4)
                c(4:4) = b
                
                if (c == 'data') exit
            end if
            pos = pos + 1
        end do
        
        ! Skip chunk size (4 bytes)
        read(30, iostat=ios) chunk_size
        
        ! Count samples by reading until end of file
        N = 0
        do while (.true.)
            read(30, iostat=ios) w
            if (ios /= 0) exit
            N = N + 1
        end do
        
        ! Rewind to data start
        close(30)
        open(unit=30, file=trim(filename), status='old', access='stream', &
             form='unformatted', iostat=ios)
        
        ! Search for "data" chunk again
        pos = 0
        c = '    '
        do while (.true.)
            read(30, iostat=ios) b
            if (pos < 4) then
                c(pos+1:pos+1) = b
            else
                c(1:3) = c(2:4)
                c(4:4) = b
                if (c == 'data') exit
            end if
            pos = pos + 1
        end do
        
        ! Skip chunk size
        read(30, iostat=ios) chunk_size
        
        ! Read all samples
        allocate(raw_samples(N))
        do i = 1, N
            read(30, iostat=ios) raw_samples(i)
            if (ios /= 0) then
                print *, "Error reading sample", i
                deallocate(raw_samples)
                close(30)
                return
            end if
        end do
        
        close(30)
        
        ! Normalize samples to [-1, 1]
        allocate(samples(N))
        do i = 1, N
            samples(i) = real(raw_samples(i), 8) / 32768.0d0
        end do
        
        deallocate(raw_samples)
        
        ! Set default values (since we're not reading the header)
        sample_rate = 44100  ! You may want to read this from header
        num_channels = 1     ! Assuming mono
        
        success = .true.
        
    end subroutine read_wav_file
    
    subroutine write_spectrum(filename, freq, magnitude, N, sample_rate)
        implicit none
        character(len=*), intent(in) :: filename
        integer, intent(in) :: N, sample_rate
        complex(kind=8), intent(in) :: freq(N)
        real(8), intent(in) :: magnitude(N)
        integer :: i
        
        open(unit=40, file=trim(filename), status='replace')
        write(40, '(A)') '# Frequency(Hz)  Magnitude'
        
        ! Write only positive frequencies (up to Nyquist)
        do i = 1, N/2
            write(40, *) real(i-1,8)*sample_rate/N, magnitude(i)
        end do
        
        close(40)
    end subroutine write_spectrum

end module wav_io

program gaussian_ft_demo
    use ft
    implicit none
    
    integer :: N, i
    real(8), allocatable :: x(:), y(:), x_recon(:), y_recon(:)
    real(8), allocatable :: k(:), ft_real(:), ft_imag(:), ft_mag(:)
    complex(kind=8), allocatable :: f_k(:), f_n_back(:)
    real(8) :: mu, sigma, L, dx, dk
    real(8) :: error
    
    print *, "=== Gaussian Fourier Transform Demo ==="
    print *, ""
    
    ! Parameters
    N = 512
    L = 20.0d0
    mu = 0.0d0
    sigma = 1.0d0
    dx = L / N
    
    ! Allocate arrays
    allocate(x(N), y(N), f_k(N), f_n_back(N))
    allocate(k(N), ft_real(N), ft_imag(N), ft_mag(N))
    allocate(x_recon(N), y_recon(N))
    
    ! Create Gaussian
    do i = 1, N
        x(i) = -L/2.0d0 + (i-1)*dx
        y(i) = exp(-0.5d0*((x(i)-mu)/sigma)**2) / (sigma*sqrt(2.0d0*PI))
    end do
    
    ! Write original Gaussian
    open(unit=50, file='gaussian_original.dat', status='replace')
    do i = 1, N
        write(50, *) x(i), y(i)
    end do
    close(50)
    
    print *, "Original Gaussian created"
    
    ! Compute Fourier Transform
    f_k = dft(y, N)
    
    ! Calculate k values (frequency space)
    dk = 2.0d0*PI / L
    do i = 1, N
        if (i <= N/2) then
            k(i) = (i-1) * dk
        else
            k(i) = (i-1-N) * dk
        end if
        ft_real(i) = real(f_k(i))
        ft_imag(i) = aimag(f_k(i))
        ft_mag(i) = abs(f_k(i))
    end do
    
    ! Write Fourier transform
    open(unit=51, file='gaussian_ft.dat', status='replace')
    do i = 1, N
        write(51, *) k(i), ft_mag(i), ft_real(i), ft_imag(i)
    end do
    close(51)
    
    print *, "Fourier Transform computed"
    
    ! Inverse Fourier Transform
    f_n_back = idft(f_k, N)
    
    do i = 1, N
        x_recon(i) = x(i)
        y_recon(i) = real(f_n_back(i))
    end do
    
    ! Write reconstructed signal
    open(unit=52, file='gaussian_reconstructed.dat', status='replace')
    do i = 1, N
        write(52, *) x_recon(i), y_recon(i)
    end do
    close(52)
    
    print *, "Inverse Transform computed"
    
    ! Calculate reconstruction error
    error = 0.0d0
    do i = 1, N
        error = error + (y(i) - y_recon(i))**2
    end do
    error = sqrt(error/N)
    
    print *, "RMS reconstruction error:", error
    print *, ""
    print *, "Files created:"
    print *, "  gaussian_original.dat"
    print *, "  gaussian_ft.dat"
    print *, "  gaussian_reconstructed.dat"
    print *, ""
    print *, "Run: gnuplot plot_gaussian_ft.gnu"
    
    deallocate(x, y, f_k, f_n_back, k, ft_real, ft_imag, ft_mag, x_recon, y_recon)
    
end program gaussian_ft_demo

module ft
    implicit none
    real(8), parameter :: PI = 4.d0*DATAN(1.D0)

    function dft(f_n, N) result(f_k)
        implicit none
        integer, intent(in) :: N
        real(8), intent(in) :: f_n(N)
        complex(kind=8) :: f_k(N)
        integer :: k, n
        complex(kind=8), parameter :: i_unit = (0.0d0, 1.0d0)
        ! Initialize output array to zero
        f_k = (0.0d0, 0.0d0)
        
        k = 0
        do while (k < N)
            n = 0
            do while (n < N)
                f_k(k+1) = f_k(k+1) + f_n(n+1) * exp(-2.0d0*PI*i_unit*n*k/N)
                n = n + 1
            end do
            k = k + 1
        end do
        
    end function dft
end module ft 

program dft_test 
    use ft 
    implicit none
    
     
contains
    

end program dft_test

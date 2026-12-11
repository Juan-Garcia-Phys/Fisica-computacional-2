! ============================================================
! Módulo:    fourier
! Propósito: transformada discreta de Fourier (DFT) como
!            producto matriz-vector, X = W x, y su inversa,
!            x = W^H X / n, para usar desde Python con F2PY.
! Compilar:  python -m numpy.f2py -c modulo_fourier.f90 -m fou
! Uso:       fou.fourier.matriz_dft(n), fou.fourier.dft(x),
!            fou.fourier.idft(xf)
! ============================================================
module fourier
  implicit none
contains

  ! matriz_dft: matriz de Fourier W de n x n,
  !             w(j,k) = exp(-2 pi i (j-1)(k-1)/n)
  ! Entrada: n
  ! Salida:  w(n,n), complejo
  subroutine matriz_dft(n, w)
    integer,    intent(in)  :: n
    complex(8), intent(out) :: w(n,n)
    real(8), parameter :: pi = 4.0d0*atan(1.0d0)
    integer(8) :: m            ! residuo de (j-1)(k-1) módulo n
    real(8)    :: angulo       ! ángulo en [0, 2 pi)
    integer    :: j, k
    do k = 1, n                ! columna (muestra)
       do j = 1, n             ! fila (oscilación): ciclo interno sobre el primer índice
          ! exp(-2 pi i m/n) solo depende del residuo de m al dividir por n:
          ! con mod el ángulo queda en [0, 2 pi) y el redondeo no crece con n.
          ! El producto se hace en integer(8) para que no se desborde con n grande.
          m = mod(int(j-1, 8)*int(k-1, 8), int(n, 8))
          angulo = 2.0d0*pi*real(m, 8)/real(n, 8)
          w(j,k) = cmplx(cos(angulo), -sin(angulo), kind=8)
       end do
    end do
  end subroutine matriz_dft

  ! dft: transformada directa, xf = W x
  ! Entradas: n, x(n) complejo
  ! Salida:   xf(n) complejo
  subroutine dft(n, x, xf)
    integer,    intent(in)  :: n
    complex(8), intent(in)  :: x(n)
    complex(8), intent(out) :: xf(n)
    complex(8), allocatable :: w(:,:)   ! dinámica: con n = 1024 ocupa 16 MiB (no va a la pila)
    allocate(w(n,n))
    call matriz_dft(n, w)
    xf = matmul(w, x)
    deallocate(w)
  end subroutine dft

  ! idft: transformada inversa, x = W^H xf / n
  ! (W^H es la transpuesta conjugada; no se resuelve ningún sistema)
  ! Entradas: n, xf(n) complejo
  ! Salida:   x(n) complejo
  subroutine idft(n, xf, x)
    integer,    intent(in)  :: n
    complex(8), intent(in)  :: xf(n)
    complex(8), intent(out) :: x(n)
    complex(8), allocatable :: w(:,:)
    allocate(w(n,n))
    call matriz_dft(n, w)
    x = matmul(conjg(transpose(w)), xf)/real(n, 8)
    deallocate(w)
  end subroutine idft

end module fourier

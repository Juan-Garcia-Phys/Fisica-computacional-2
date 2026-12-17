! ============================================================
! Módulo:    edo   (librería edof, Taller 11)
! Propósito: caída con arrastre cuadrático del aire,
!            dv/dt = g (1 - v^2/vt^2), resuelta con Euler,
!            RK2 (punto medio) y RK4.
! Compilar:  python -m numpy.f2py -c modulo_edo.f90 -m edof
! ============================================================
module edo
  implicit none
  real(8), parameter :: g  = 9.81d0      ! aceleración de la gravedad [m/s^2]
  real(8), parameter :: vt = 50.0d0      ! velocidad terminal [m/s]
contains

  ! f: tasa de cambio de la velocidad (la ley física).
  ! El término g v^2/vt^2 es la desaceleración por el arrastre;
  ! se anula en v = 0 y compensa a g justo en v = vt.
  function f(t, v) result(dvdt)
    real(8), intent(in) :: t, v          ! t no aparece en la ley, pero se recibe
    real(8) :: dvdt                      ! para que la interfaz sea la general f(t, y)
    dvdt = g*(1.0d0 - v*v/(vt*vt))
  end function f

  ! paso: avanza un paso h desde (t, v) con el método indicado.
  ! metodo = 1 Euler, 2 RK2 (punto medio), 3 RK4.
  ! Cada etapa llama a f; la solución analítica no se usa aquí.
  function paso(metodo, t, v, h) result(v_nuevo)
    integer, intent(in) :: metodo
    real(8), intent(in) :: t, v, h
    real(8) :: v_nuevo, k1, k2, k3, k4

    k1 = f(t, v)                                   ! pendiente al inicio (común a los tres)
    select case (metodo)
    case (1)                                       ! Euler: rectángulo izquierdo
       v_nuevo = v + h*k1
    case (2)                                       ! RK2: pendiente en el punto medio,
       k2 = f(t + h/2, v + h/2*k1)                 ! estimado con medio paso de Euler
       v_nuevo = v + h*k2
    case (3)                                       ! RK4: equivalente de Simpson
       k2 = f(t + h/2, v + h/2*k1)                 ! punto medio estimado con k1
       k3 = f(t + h/2, v + h/2*k2)                 ! punto medio estimado con k2
       k4 = f(t + h,   v + h*k3)                   ! final del paso estimado con k3
       v_nuevo = v + h/6*(k1 + 2*k2 + 2*k3 + k4)
    case default
       ! Método no válido: se devuelve v sin cambio (el módulo no usa stop
       ! ni imprime); desde Python se ve como una solución constante.
       v_nuevo = v
    end select
  end function paso

  ! resolver: aplica n pasos del método desde t = 0, v = v0.
  ! Devuelve t(n+1) y v(n+1); el índice 0 es la condición inicial.
  subroutine resolver(metodo, h, n, v0, t, v)
    integer, intent(in)  :: metodo, n
    real(8), intent(in)  :: h, v0
    real(8), intent(out) :: t(0:n), v(0:n)
    integer :: i

    t(0) = 0.0d0
    v(0) = v0
    do i = 1, n
       v(i) = paso(metodo, t(i-1), v(i-1), h)      ! primero v con el t del inicio del paso,
       t(i) = i*h                                  ! después t; i*h evita acumular redondeo
    end do
  end subroutine resolver

end module edo

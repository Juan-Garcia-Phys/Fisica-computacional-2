! ============================================================
! Módulo:    opciones
! Proyecto:  Valoración de opciones financieras con Monte Carlo
!            (Proyecto final 8, Física Computacional 106018C)
! Propósito: núcleo numérico del proyecto, para usar desde
!            Python con F2PY:
!              - números gaussianos con el método de Box-Muller
!              - función de distribución normal Phi(x) con Simpson
!              - fórmula cerrada de Black-Scholes (call y put)
!              - precio de la opción por Monte Carlo, con su error
!              - volatilidad implícita por bisección
! Compilar:  python -m numpy.f2py -c modulo_opciones.f90 -m opc
! Uso:       import opc;  opc.opciones.<subrutina>(...)
! Unidades:  precios en la misma moneda que S0 y K; r y sigma
!            anuales; T en años.
! ============================================================
module opciones
  implicit none
  ! Constante pi en doble precisión (atan(1) = pi/4)
  real(8), parameter :: pi = 4.0d0*atan(1.0d0)
contains

  ! ----------------------------------------------------------
  ! semilla: fija la semilla del generador uniforme de Fortran
  ! (random_number), para que los resultados sean reproducibles.
  ! Entrada: s, entero (la "semilla" que elige el usuario)
  ! El generador necesita un arreglo de enteros cuyo tamaño
  ! depende del compilador; se pide ese tamaño y se llena con
  ! valores distintos derivados de s.
  ! ----------------------------------------------------------
  subroutine semilla(s)
    integer, intent(in) :: s
    integer :: n, i
    integer, allocatable :: valores(:)
    call random_seed(size=n)                  ! cuántos enteros usa el generador
    allocate(valores(n))
    do i = 1, n
       valores(i) = s + 104729*(i - 1)        ! valores distintos entre sí (104729 es primo)
    end do
    call random_seed(put=valores)             ! fija el estado del generador
    deallocate(valores)
  end subroutine semilla

  ! ----------------------------------------------------------
  ! par_gaussiano: un par de números normales estándar
  ! independientes, z1 y z2 ~ N(0,1), con el método de
  ! Box-Muller (Press et al., sec. 7.2):
  !     z1 = sqrt(-2 ln u1) cos(2 pi u2)
  !     z2 = sqrt(-2 ln u1) sin(2 pi u2)
  ! con u1, u2 uniformes en (0, 1].
  ! Salida: z1, z2
  ! ----------------------------------------------------------
  subroutine par_gaussiano(z1, z2)
    real(8), intent(out) :: z1, z2
    real(8) :: u1, u2, radio
    call random_number(u1)                    ! uniforme en [0, 1)
    call random_number(u2)
    u1 = 1.0d0 - u1                           ! pasa a (0, 1]: evita log(0) = -infinito
    radio = sqrt(-2.0d0*log(u1))              ! "radio" de la pareja en el plano (z1, z2)
    z1 = radio*cos(2.0d0*pi*u2)               ! u2 da el ángulo, uniforme en [0, 2 pi)
    z2 = radio*sin(2.0d0*pi*u2)
  end subroutine par_gaussiano

  ! ----------------------------------------------------------
  ! box_muller: arreglo de n números normales estándar.
  ! Cada llamada a par_gaussiano produce dos números; si n es
  ! impar, el último par se usa solo a medias.
  ! Entrada: n
  ! Salida:  z(n)
  ! ----------------------------------------------------------
  subroutine box_muller(n, z)
    integer, intent(in)  :: n
    real(8), intent(out) :: z(n)
    real(8) :: z1, z2
    integer :: i
    do i = 1, n, 2                            ! de dos en dos
       call par_gaussiano(z1, z2)
       z(i) = z1
       if (i + 1 <= n) z(i + 1) = z2          ! protege el caso n impar
    end do
  end subroutine box_muller

  ! ----------------------------------------------------------
  ! phi: función de distribución normal estándar,
  !     Phi(x) = 1/2 + (1/sqrt(2 pi)) * integral_0^x exp(-t^2/2) dt
  ! La integral se calcula con la regla de Simpson compuesta con
  ! m subintervalos (m debe ser par; si es impar se usa m + 1).
  ! Para x < 0 la integral sale negativa y la fórmula sigue
  ! siendo válida, porque Phi(-x) = 1 - Phi(x).
  ! Entradas: x, m
  ! Salida:   valor de Phi(x)
  ! ----------------------------------------------------------
  function phi(x, m) result(valor)
    real(8), intent(in) :: x
    integer, intent(in) :: m
    real(8) :: valor
    real(8) :: h, suma, t
    integer :: i, mm
    mm = m
    if (mod(mm, 2) /= 0) mm = mm + 1          ! Simpson necesita un número par de subintervalos
    h = x/mm                                  ! paso (negativo si x < 0)
    suma = densidad(0.0d0) + densidad(x)      ! extremos, con peso 1
    do i = 1, mm - 1
       t = i*h
       if (mod(i, 2) == 1) then
          suma = suma + 4.0d0*densidad(t)     ! puntos impares: peso 4
       else
          suma = suma + 2.0d0*densidad(t)     ! puntos pares interiores: peso 2
       end if
    end do
    valor = 0.5d0 + h/3.0d0*suma              ! 1/2 = área de la mitad negativa
  end function phi

  ! densidad: densidad normal estándar, exp(-t^2/2)/sqrt(2 pi)
  function densidad(t) result(f)
    real(8), intent(in) :: t
    real(8) :: f
    f = exp(-0.5d0*t*t)/sqrt(2.0d0*pi)
  end function densidad

  ! ----------------------------------------------------------
  ! black_scholes: precio exacto de la call y la put europeas
  ! en el modelo de Black-Scholes (Black y Scholes, 1973):
  !     C = S0 Phi(d1) - K e^{-rT} Phi(d2)
  !     P = K e^{-rT} Phi(-d2) - S0 Phi(-d1)
  !     d1,2 = [ln(S0/K) + (r +- sigma^2/2) T] / (sigma sqrt(T))
  ! La put se calcula con su propia fórmula (no con la paridad),
  ! para que la paridad put-call sea una prueba independiente.
  ! Entradas: s0, k, r, sigma, t, m (subintervalos de Simpson)
  ! Salidas:  c (call), p (put)
  ! ----------------------------------------------------------
  subroutine black_scholes(s0, k, r, sigma, t, m, c, p)
    real(8), intent(in)  :: s0, k, r, sigma, t
    integer, intent(in)  :: m
    real(8), intent(out) :: c, p
    real(8) :: d1, d2
    d1 = (log(s0/k) + (r + 0.5d0*sigma**2)*t)/(sigma*sqrt(t))
    d2 = d1 - sigma*sqrt(t)
    c = s0*phi(d1, m) - k*exp(-r*t)*phi(d2, m)
    p = k*exp(-r*t)*phi(-d2, m) - s0*phi(-d1, m)
  end subroutine black_scholes

  ! ----------------------------------------------------------
  ! monte_carlo: precio de la call y la put europeas por
  ! Monte Carlo. Para cada trayectoria i = 1, ..., n:
  !     S_T = S0 exp[(r - sigma^2/2) T + sigma sqrt(T) Z_i]
  ! (solución exacta del movimiento browniano geométrico: no hay
  ! que discretizar el tiempo). El precio es el valor esperado
  ! descontado del pago:
  !     C ~ e^{-rT} (1/n) sum max(S_T - K, 0)
  !     P ~ e^{-rT} (1/n) sum max(K - S_T, 0)
  ! El error estándar es e^{-rT} s/sqrt(n), con s la desviación
  ! estándar muestral de los pagos: decrece como 1/sqrt(n).
  ! Los números Z se generan de a dos y no se guardan en memoria,
  ! así que n puede ser de decenas de millones.
  ! La call y la put usan las mismas trayectorias.
  ! Entradas: s0, k, r, sigma, t, n
  ! Salidas:  c, err_c (call y su error estándar)
  !           p, err_p (put y su error estándar)
  ! ----------------------------------------------------------
  subroutine monte_carlo(s0, k, r, sigma, t, n, c, err_c, p, err_p)
    real(8), intent(in)  :: s0, k, r, sigma, t
    integer, intent(in)  :: n
    real(8), intent(out) :: c, err_c, p, err_p
    real(8) :: deriva, difusion, z(2), st, pago_c, pago_p
    real(8) :: suma_c, suma2_c, suma_p, suma2_p, media_c, media_p, var_c, var_p, desc
    integer :: i, j, usados
    deriva   = (r - 0.5d0*sigma**2)*t         ! parte determinista del exponente
    difusion = sigma*sqrt(t)                  ! factor que multiplica a Z
    suma_c = 0.0d0;  suma2_c = 0.0d0          ! acumuladores: suma de pagos y de pagos al cuadrado
    suma_p = 0.0d0;  suma2_p = 0.0d0
    usados = 0
    do i = 1, n, 2
       call par_gaussiano(z(1), z(2))         ! dos trayectorias por cada par de Box-Muller
       do j = 1, 2
          if (usados == n) exit               ! n impar: se descarta el último número
          usados = usados + 1
          st = s0*exp(deriva + difusion*z(j)) ! precio de la acción en la fecha T
          pago_c = max(st - k, 0.0d0)         ! pago de la call
          pago_p = max(k - st, 0.0d0)         ! pago de la put
          suma_c = suma_c + pago_c;  suma2_c = suma2_c + pago_c**2
          suma_p = suma_p + pago_p;  suma2_p = suma2_p + pago_p**2
       end do
    end do
    desc = exp(-r*t)                          ! factor de descuento
    media_c = suma_c/n;  media_p = suma_p/n
    ! varianza muestral: (sum x^2 - n media^2)/(n - 1)
    var_c = (suma2_c - n*media_c**2)/(n - 1)
    var_p = (suma2_p - n*media_p**2)/(n - 1)
    c = desc*media_c;  err_c = desc*sqrt(var_c/n)
    p = desc*media_p;  err_p = desc*sqrt(var_p/n)
  end subroutine monte_carlo

  ! ----------------------------------------------------------
  ! vol_implicita: volatilidad sigma tal que el precio de
  ! Black-Scholes de la call es igual a un precio observado,
  !     f(sigma) = C_BS(sigma) - c_obs = 0,
  ! por bisección en el intervalo [a, b]. C_BS crece con sigma,
  ! así que la raíz es única si f(a) y f(b) tienen signos
  ! opuestos. Se para cuando el intervalo mide menos que tol.
  ! Entradas: c_obs, s0, k, r, t, m, a, b, tol
  ! Salidas:  sigma (la raíz), iter (iteraciones usadas),
  !           info = 0 si funcionó; 1 si [a, b] no encierra
  !           la raíz (no se usa stop, para no cerrar Python)
  ! ----------------------------------------------------------
  subroutine vol_implicita(c_obs, s0, k, r, t, m, a, b, tol, sigma, iter, info)
    real(8), intent(in)  :: c_obs, s0, k, r, t, a, b, tol
    integer, intent(in)  :: m
    real(8), intent(out) :: sigma
    integer, intent(out) :: iter, info
    real(8) :: izq, der, medio, f_izq, f_medio, c, p
    integer, parameter :: max_iter = 200      ! tope de seguridad
    izq = a;  der = b
    call black_scholes(s0, k, r, izq, t, m, c, p);  f_izq = c - c_obs
    call black_scholes(s0, k, r, der, t, m, c, p)
    if (f_izq*(c - c_obs) > 0.0d0) then       ! mismo signo en los extremos: no hay raíz encerrada
       sigma = 0.0d0;  iter = 0;  info = 1
       return
    end if
    info = 0
    do iter = 1, max_iter
       medio = 0.5d0*(izq + der)
       call black_scholes(s0, k, r, medio, t, m, c, p);  f_medio = c - c_obs
       if (f_izq*f_medio <= 0.0d0) then       ! la raíz está en la mitad izquierda
          der = medio
       else                                   ! la raíz está en la mitad derecha
          izq = medio;  f_izq = f_medio
       end if
       if (der - izq < tol) exit              ! criterio de parada: intervalo pequeño
    end do
    iter = min(iter, max_iter)
    sigma = 0.5d0*(izq + der)
  end subroutine vol_implicita

end module opciones

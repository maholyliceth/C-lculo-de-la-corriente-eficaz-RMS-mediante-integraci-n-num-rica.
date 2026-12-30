
import math



# FUNCIONES AUXILIARES


def error_relativo_porcentual(exacto, aproximado):
    """Calcula el error relativo porcentual."""
    if exacto == 0:
        raise ValueError("El valor exacto no puede ser cero.")
    return abs((exacto - aproximado) / exacto) * 100


def mostrar_resultado(nombre, aproximado, exacto):
    """Imprime una aproximacion y su error relativo porcentual."""
    error = error_relativo_porcentual(exacto, aproximado)
    print(f"{nombre:<28} Aproximado = {aproximado:.8f} | Error = {error:.6f} %")



# PARTE 1: INTEGRACION - NEWTON-COTES


def trapecio(f, a, b, n):
    """Calcula la integral de f entre a y b con n segmentos."""
    if n <= 0:
        raise ValueError("n debe ser un entero positivo.")

    h = (b - a) / n
    suma = f(a) + f(b)

    for i in range(1, n):
        x_i = a + i * h
        suma += 2 * f(x_i)

    return (h / 2) * suma


def simpson_13(f, a, b, n):
    """Calcula la integral con Simpson 1/3; n debe ser par."""
    if n <= 0 or n % 2 != 0:
        raise ValueError("n debe ser un entero positivo y par.")

    h = (b - a) / n
    suma = f(a) + f(b)

    for i in range(1, n):
        x_i = a + i * h
        if i % 2 == 1:
            suma += 4 * f(x_i)
        else:
            suma += 2 * f(x_i)

    return (h / 3) * suma



# PARTE 2: INTEGRACION AVANZADA


def romberg(f, a, b):
    """Aplica Romberg con las aproximaciones del trapecio n=1, 2 y 4."""
    I1 = trapecio(f, a, b, 1)
    I2 = trapecio(f, a, b, 2)
    I4 = trapecio(f, a, b, 4)

    A = (4 * I2 - I1) / 3
    B = (4 * I4 - I2) / 3

    return (16 * B - A) / 15


def gauss_legendre_2(f, a, b):
    """Aplica la cuadratura de Gauss-Legendre de dos puntos."""
    x1 = (a + b) / 2 - (b - a) / (2 * math.sqrt(3))
    x2 = (a + b) / 2 + (b - a) / (2 * math.sqrt(3))

    return ((b - a) / 2) * (f(x1) + f(x2))



# PARTE 3: DIFERENCIACION NUMERICA


def derivadas(f, x, h):
    """Devuelve las derivadas hacia adelante, hacia atras y centrada."""
    if h == 0:
        raise ValueError("h no puede ser cero.")

    adelante = (f(x + h) - f(x)) / h
    atras = (f(x) - f(x - h)) / h
    centrada = (f(x + h) - f(x - h)) / (2 * h)

    return adelante, atras, centrada



# PARTE 4: ECUACIONES DIFERENCIALES ORDINARIAS


def euler(f, t0, y0, h, pasos):
    """Resuelve dy/dt=f(t,y) con el metodo de Euler."""
    if pasos < 0:
        raise ValueError("El numero de pasos no puede ser negativo.")

    t, y = t0, y0

    for _ in range(pasos):
        y = y + h * f(t, y)
        t = t + h

    return y


def rk4(f, t0, y0, h, pasos):
    """Resuelve dy/dt=f(t,y) con Runge-Kutta de cuarto orden."""
    if pasos < 0:
        raise ValueError("El numero de pasos no puede ser negativo.")

    t, y = t0, y0

    for _ in range(pasos):
        k1 = f(t, y)
        k2 = f(t + h / 2, y + k1 * h / 2)
        k3 = f(t + h / 2, y + k2 * h / 2)
        k4 = f(t + h, y + k3 * h)

        y = y + (h / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
        t = t + h

    return y



# FUNCIONES DE LOS PROBLEMAS DE LA GUIA


p = lambda x: 0.2 + 25*x - 200*x**2 + 675*x**3 - 900*x**4 + 400*x**5
q = lambda x: -0.1*x**4 - 0.15*x**3 - 0.5*x**2 - 0.25*x + 1.2
g = lambda t, y: 4 * math.exp(0.8*t) - 0.5*y

EXACTO_INTEGRAL_P = 1.640533
EXACTO_DERIVADA_Q = -0.9125
EXACTO_EDO = 3.751521



# ACTIVIDAD 1: PRUEBAS P1 A P6


def ejecutar_actividad_1():
    print("\n" + "=" * 68)
    print("ACTIVIDAD 1: INTEGRACION, DIFERENCIACION Y EDO")
    print("=" * 68)

    # P1: Regla del trapecio
    print("\nP1. REGLA DEL TRAPECIO")
    for n in (1, 2, 4):
        aproximado = trapecio(p, 0, 0.8, n)
        mostrar_resultado(f"Trapecio n={n}", aproximado, EXACTO_INTEGRAL_P)

    # P2: Simpson 1/3
    print("\nP2. SIMPSON 1/3")
    for n in (2, 4):
        aproximado = simpson_13(p, 0, 0.8, n)
        mostrar_resultado(f"Simpson 1/3 n={n}", aproximado, EXACTO_INTEGRAL_P)

    # P3: Romberg
    print("\nP3. METODO DE ROMBERG")
    aproximado = romberg(p, 0, 0.8)
    mostrar_resultado("Romberg", aproximado, EXACTO_INTEGRAL_P)
    print("Romberg combina aproximaciones previas del trapecio (extrapolacion")
    print("de Richardson) para cancelar errores sin requerir nodos adicionales.")

    # P4: Gauss-Legendre
    print("\nP4. GAUSS-LEGENDRE DE DOS PUNTOS")
    aproximado = gauss_legendre_2(p, 0, 0.8)
    mostrar_resultado("Gauss-Legendre", aproximado, EXACTO_INTEGRAL_P)
    trapecio_un_segmento = trapecio(p, 0, 0.8, 1)
    mostrar_resultado("Trapecio n=1", trapecio_un_segmento, EXACTO_INTEGRAL_P)

    # P5: Diferenciacion
    print("\nP5. DIFERENCIACION NUMERICA")
    for h in (0.5, 0.25):
        adelante, atras, centrada = derivadas(q, 0.5, h)
        print(f"\nh = {h}")
        mostrar_resultado("Hacia adelante", adelante, EXACTO_DERIVADA_Q)
        mostrar_resultado("Hacia atras", atras, EXACTO_DERIVADA_Q)
        mostrar_resultado("Centrada", centrada, EXACTO_DERIVADA_Q)

    # P6: Euler y RK4
    print("\nP6. ECUACION DIFERENCIAL: EULER Y RK4")
    resultado_euler = euler(g, 0, 2, 0.5, 1)
    resultado_rk4 = rk4(g, 0, 2, 0.5, 1)
    mostrar_resultado("Euler h=0.5", resultado_euler, EXACTO_EDO)
    mostrar_resultado("RK4 h=0.5", resultado_rk4, EXACTO_EDO)



# ACTIVIDAD 2: CORRIENTE EFICAZ DE UN CIRCUITO


def corriente_cuadrada(t):
    """Cuadrado de i(t)=10*exp(-t)*sen(2*pi*t), en 0 <= t <= 0.5."""
    corriente = 10 * math.exp(-t) * math.sin(2 * math.pi * t)
    return corriente ** 2


def ejecutar_actividad_2():
    print("\n" + "=" * 68)
    print("ACTIVIDAD 2: CORRIENTE EFICAZ DE UN CIRCUITO")
    print("=" * 68)

    a, b = 0.0, 0.5
    integral_exacta = 15.41261
    periodo = 1.0

    print("\nAproximaciones de la integral:")
    for n in (2, 4, 8):
        valor_trapecio = trapecio(corriente_cuadrada, a, b, n)
        mostrar_resultado(f"Trapecio n={n}", valor_trapecio, integral_exacta)

        valor_simpson = simpson_13(corriente_cuadrada, a, b, n)
        mostrar_resultado(f"Simpson 1/3 n={n}", valor_simpson, integral_exacta)

    valor_romberg = romberg(corriente_cuadrada, a, b)
    valor_gauss = gauss_legendre_2(corriente_cuadrada, a, b)

    print("\nMetodos de integracion avanzada:")
    mostrar_resultado("Romberg", valor_romberg, integral_exacta)
    mostrar_resultado("Gauss-Legendre", valor_gauss, integral_exacta)

    # Se utiliza el resultado de mayor precision entre los metodos evaluados.
    resultados = {
        "Romberg": valor_romberg,
        "Gauss-Legendre": valor_gauss,
        "Simpson 1/3 n=8": simpson_13(corriente_cuadrada, a, b, 8),
        "Trapecio n=8": trapecio(corriente_cuadrada, a, b, 8),
    }
    mejor_metodo = min(
        resultados,
        key=lambda nombre: error_relativo_porcentual(integral_exacta, resultados[nombre])
    )
    mejor_integral = resultados[mejor_metodo]
    corriente_rms = math.sqrt(mejor_integral / periodo)

    print(f"\nMetodo con menor error entre los calculados: {mejor_metodo}")
    print(f"Integral aproximada: {mejor_integral:.8f}")
    print(f"Corriente eficaz (RMS): {corriente_rms:.8f} A")



# PROGRAMA PRINCIPAL


if __name__ == "__main__":
    ejecutar_actividad_1()
    ejecutar_actividad_2()

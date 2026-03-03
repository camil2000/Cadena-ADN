#  SISTEMA DE ANÁLISIS DE CADENAS DE ADN

class CadenaADN:
    def __init__(self, identificador, etiqueta, nucleotidos, peligro):
        self.identificador = identificador
        self.etiqueta = etiqueta
        self.nucleotidos = nucleotidos
        self.peligro = peligro

class Celda:
    def __init__(self, contenido):
        self.contenido = contenido
        self.proxima = None


# 1. REGISTRAR NUEVA CADENA
def insertar_cadena(inicio, nueva):
    if inicio is None:
        return Celda(nueva)
    if inicio.proxima is None:
        inicio.proxima = Celda(nueva)
        return inicio
    insertar_cadena(inicio.proxima, nueva)
    return inicio


# 2. CONTAR PATRÓN EN UNA CADENA (Tail Recursion)
def buscar_patron(nucleotidos, patron, pos=0, conteo=0):
    if pos > len(nucleotidos) - len(patron):
        return conteo
    hallado = 1 if nucleotidos[pos:pos + len(patron)] == patron else 0
    return buscar_patron(nucleotidos, patron, pos + 1, conteo + hallado)

def mostrar_ocurrencias(inicio, patron):
    if inicio is None:
        return
    veces = buscar_patron(inicio.contenido.nucleotidos, patron)
    print(f"ID: {inicio.contenido.identificador} | Seq: {inicio.contenido.nucleotidos} -> '{patron}' ocurre {veces} veces.")
    mostrar_ocurrencias(inicio.proxima, patron)


# 3. NIVEL DE PELIGRO PROMEDIO (Tail Recursion Obligatoria)
def calcular_promedio(inicio, acum_peligro=0, acum_cantidad=0):
    if inicio is None:
        return acum_peligro / acum_cantidad if acum_cantidad > 0 else 0
    return calcular_promedio(inicio.proxima, acum_peligro + inicio.contenido.peligro, acum_cantidad + 1)


# 4. CADENA MÁS EXTENSA (Tail Recursion)
def encontrar_mas_larga(inicio, actual_max=None):
    if inicio is None:
        return actual_max.contenido if actual_max else None
    if actual_max is None or len(inicio.contenido.nucleotidos) > len(actual_max.contenido.nucleotidos):
        return encontrar_mas_larga(inicio.proxima, inicio)
    return encontrar_mas_larga(inicio.proxima, actual_max)


# 5. GENERAR SUBCADENAS POSIBLES
def sufijos_desde(cadena, largo=1):
    if largo > len(cadena):
        return []
    return [cadena[:largo]] + sufijos_desde(cadena, largo + 1)

def subcadenas_posibles(cadena):
    if len(cadena) == 0:
        return []
    return sufijos_desde(cadena) + subcadenas_posibles(cadena[1:])


# 6. MÁS 'A' QUE 'T' (Resuelto en el retorno, SIN globales)
def conteo_relativo(cadena):
    if len(cadena) == 0:
        return 0
    base = cadena[0]
    peso = 1 if base == 'A' else (-1 if base == 'T' else 0)
    return peso + conteo_relativo(cadena[1:])

def predominan_adeninas(cadena):
    return conteo_relativo(cadena) > 0


# 7. SIMULACIÓN DE MUTACIÓN (Resuelto en el retorno)
def aplicar_mutacion(cadena):
    if len(cadena) == 0:
        return ""
    base = cadena[0]
    mutada = 'T' if base == 'A' else ('A' if base == 'T' else base)
    return mutada + aplicar_mutacion(cadena[1:])


#  PRUEBAS
if __name__ == "__main__":
    print("--- INICIANDO SISTEMA DE ANÁLISIS DE ADN ---\n")

    # 1. Registro
    registro = None
    registro = insertar_cadena(registro, CadenaADN(1, "Lab-Norte-01", "ATGATAT",   8))
    registro = insertar_cadena(registro, CadenaADN(2, "Lab-Norte-02", "GCTAGCTA",  3))
    registro = insertar_cadena(registro, CadenaADN(3, "Lab-Sur-01",   "ATATATGG", 15))
    registro = insertar_cadena(registro, CadenaADN(4, "Lab-Sur-02",   "TTGCAA",    6))

    # 2. Ocurrencias del patrón
    print("2. OCURRENCIAS DEL PATRÓN 'AT':")
    mostrar_ocurrencias(registro, "AT")

    # 3. Promedio de peligro
    promedio = calcular_promedio(registro)
    print(f"\n3. PELIGRO PROMEDIO (Tail Recursion): {promedio:.2f}")

    # 4. Cadena más larga
    larga = encontrar_mas_larga(registro)
    if larga:
        print(f"\n4. CADENA MÁS LARGA: {larga.nucleotidos} (ID: {larga.identificador})")

    # 5. Subcadenas
    muestra_sub = "ATGC"
    print(f"\n5. SUBCADENAS DE '{muestra_sub}':")
    print(subcadenas_posibles(muestra_sub))

    # 6. ¿Más A que T?
    muestra_at = "AATGATAT"
    print(f"\n6. ¿LA SECUENCIA '{muestra_at}' TIENE MÁS 'A' QUE 'T'?")
    print("Resultado:", predominan_adeninas(muestra_at))

    # 7. Mutación genética
    muestra_mut = "TACGCTA"
    print(f"\n7. MUTACIÓN DE '{muestra_mut}':")
    print("Resultado:", aplicar_mutacion(muestra_mut))
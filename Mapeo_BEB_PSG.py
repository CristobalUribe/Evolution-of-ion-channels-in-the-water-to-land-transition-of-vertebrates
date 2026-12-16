#!/usr/bin/env python3
"""Mapeo BEB -> BestMSA -> proteína de destino (humano o alternativa). Python 3, sin dependencias externas.
Conserva las funciones y el flujo de la guía. Solo admite cleandata=0.
"""
import argparse
import csv
import re
import sys
from collections import Counter
from pathlib import Path

# NUEVO V2: etiquetas exactas comprobadas en el BestMSA y FASTA de OG6.
# Se prefiere una sola especie por OG, no una especie diferente por sitio.
PRIORIDAD = ['Humano', 'Mouse', 'Conejo', 'Perro', 'Gallina', 'Xetro']


def leer_parametro_ctl(ruta, parametro):
    with ruta.open() as archivo:
        for linea in archivo:
            linea = linea.split('*')[0].strip()
            if '=' in linea:
                partes = linea.split('=', 1)
                nombre = partes[0].strip()
                valor = partes[1].strip()
                if parametro == nombre:
                    return valor
    return None


def leer_beb(ruta, n_especies, n_codones):
    posiciones, aminoacidos, probabilidades = [], [], []
    texto = ruta.read_text()
    # NUEVO: distinguir una corrida incompleta de un BEB sin sitios marcados.
    if not re.search(r'^\s*Time used:', texto, re.M):
        raise ValueError('Salida PAML incompleta: falta Time used')
    dimensiones = re.findall(r'\bns\s*=\s*(\d+)\s+ls\s*=\s*(\d+)', texto)
    if not dimensiones or any((int(ns), int(ls)) != (n_especies, n_codones)
                              for ns, ls in dimensiones):
        raise ValueError('ns/ls de PAML no concuerdan con la entrada')
    bloques = re.split(r'^\s*Bayes Empirical Bayes \(BEB\).*$', texto, flags=re.M)
    if len(bloques) == 1:
        raise ValueError('No existe bloque BEB; revisar corrida')
    if len(bloques) != 2:
        raise ValueError('Más de un bloque BEB; no se puede elegir automáticamente')
    # Buscar el encabezado de sitios del modelo branch-site, no el bloque NEB.
    lineas = bloques[1].splitlines()
    inicio = next((i for i, l in enumerate(lineas)
                   if 'Positive sites for foreground lineages' in l), None)
    if inicio is None:
        raise ValueError('No se encontró encabezado de sitios BEB branch-site')
    vistos = set()
    for linea in lineas[inicio+1:]:
        linea = linea.strip()
        if not linea:
            # Se permiten líneas vacías antes de la primera fila.
            if vistos:
                break
            continue
        if linea.startswith(('The grid', 'Posterior', 'Time used', 'No positive sites')):
            break
        partes = linea.split()
        if len(partes) < 3 or not partes[0].isdigit():
            raise ValueError('Fila BEB no reconocida: ' + linea[:100])
        posicion = int(partes[0])
        probabilidad = float(partes[2].replace('*', ''))
        if posicion in vistos or not 1 <= posicion <= n_codones or not 0 <= probabilidad <= 1:
            raise ValueError('Posición/probabilidad BEB inválida o duplicada')
        vistos.add(posicion)
        # Conservamos el criterio original: sitios señalados con * o ** por PAML.
        if '*' in partes[2]:
            posiciones.append(posicion)
            aminoacidos.append(partes[1])
            probabilidades.append(probabilidad)
    return posiciones, aminoacidos, probabilidades


def leer_fasta(ruta):
    # NUEVO: guardar cada encabezado por separado para evitar concatenar
    # dos proteínas humanas si el OG contiene duplicados.
    secuencias = {}
    encabezado = None
    partes = []
    with ruta.open() as archivo:
        for linea in archivo:
            linea = linea.strip()
            if not linea:
                continue
            if linea.startswith('>'):
                if encabezado is not None:
                    secuencias[encabezado] = ''.join(partes).upper()
                encabezado = linea[1:]
                if not encabezado or encabezado in secuencias:
                    raise ValueError('Encabezado FASTA vacío o duplicado: ' + encabezado)
                partes = []
            else:
                if encabezado is None:
                    raise ValueError('Secuencia FASTA sin encabezado')
                partes.append(linea)
    if encabezado is not None:
        secuencias[encabezado] = ''.join(partes).upper()
    if not secuencias or any(not s for s in secuencias.values()):
        raise ValueError('FASTA vacío o con secuencia vacía: ' + str(ruta))
    return secuencias


def buscar_especie(secuencias, especie, original=False):
    # NUEVO V2: el mismo lector sirve para cualquier especie. Los encabezados
    # originales terminan en [Mouse], [Humano], etc.; BestMSA usa el nombre corto.
    candidatos = [h for h in secuencias if
                  (h.endswith(f'[{especie}]') if original else h.split()[0] == especie)]
    if len(candidatos) > 1:
        raise ValueError(f'Más de una secuencia de {especie}: no se elige arbitrariamente')
    if not candidatos:
        return None, None
    h = candidatos[0]
    return h, secuencias[h]


def elegir_especie(secuencias, alineadas, originales, prioridad):
    # NUEVO V2: buscar humano, ratón, etc. en las tres fuentes independientes.
    # Si falta en TODAS, probar la siguiente. Si falta solo en una, hay una
    # inconsistencia que no debe ocultarse cambiando de especie.
    for especie in prioridad:
        _, proteina_alineada = buscar_especie(alineadas, especie)
        encabezado, proteina_original = buscar_especie(originales, especie, original=True)
        nucleotidos = secuencias.get(especie)
        presencia = [s is not None for s in (proteina_alineada, proteina_original, nucleotidos)]
        if any(presencia) and not all(presencia):
            raise ValueError(f'Presencia discordante de {especie} entre PAML, BestMSA y FASTA original')
        if all(presencia):
            if proteina_alineada.replace('-', '') != proteina_original:
                raise ValueError(f'Proteínas completas de {especie} no son idénticas')
            return especie, encabezado, proteina_alineada, proteina_original, nucleotidos
    return None, None, None, None, None


def calcular_posicion_real(secuencia, columna):
    if not 1 <= columna <= len(secuencia):
        raise ValueError('Columna original fuera de rango')
    residuo = secuencia[columna-1]
    if residuo == '-':
        return None
    fragmento = secuencia[:columna]
    fragmento_sin_gaps = fragmento.replace('-', '')
    return len(fragmento_sin_gaps)


def leer_alineamiento_paml(ruta):
    # NUEVO: leer las dimensiones y consumir exactamente esa cantidad de
    # nucleótidos por especie. Ya no dependemos de letras minúsculas en el ID.
    # Formato secuencial del pipeline: nombre en una línea independiente.
    with ruta.open() as archivo:
        cabecera = next((l.strip() for l in archivo if l.strip()), '').split()
        if len(cabecera) != 2:
            raise ValueError('Se esperaba cabecera PAML secuencial: ns longitud')
        n_especies, longitud = map(int, cabecera)
        if n_especies < 1 or longitud < 3 or longitud % 3:
            raise ValueError('Dimensiones PAML inválidas')
        secuencias = {}
        for _ in range(n_especies):
            identificador = next((l.strip() for l in archivo if l.strip()), '')
            if not identificador or len(identificador.split()) != 1 or identificador in secuencias:
                raise ValueError('ID PAML inválido o duplicado: ' + identificador)
            partes = []
            largo = 0
            while largo < longitud:
                linea = next(archivo, None)
                if linea is None:
                    raise ValueError('Secuencia PAML truncada: ' + identificador)
                linea = ''.join(linea.split()).upper()
                if not re.fullmatch(r'[ACGTURYKMSWBDHVNX?\-]*', linea):
                    raise ValueError('Línea nucleotídica inválida: ' + identificador)
                partes.append(linea)
                largo += len(linea)
            if largo != longitud:
                raise ValueError('Longitud nucleotídica incorrecta: ' + identificador)
            secuencias[identificador] = ''.join(partes)
        if any(l.strip() for l in archivo):
            raise ValueError('Contenido extra después de las secuencias PAML')
    return secuencias, longitud


def leer_primera_especie(secuencias):
    # NUEVO: los diccionarios conservan el orden de lectura en Python >=3.7.
    return next(iter(secuencias))


def recuperar_codon(secuencia, posicion):
    inicio = (posicion-1)*3
    fin = inicio+3
    return secuencia[inicio:fin]


def leer_columnas_conservadas(ruta):
    conservadas = []
    total = 0
    with ruta.open(newline='') as archivo:
        lector = csv.DictReader(archivo, delimiter='\t')
        for fila in lector:
            total += 1
            columna = int(fila['original_column'])
            # NUEVO: verificar que la auditoría esté ordenada y sin duplicados.
            if columna != total:
                raise ValueError('Auditoría con columnas faltantes, duplicadas o desordenadas')
            if fila['action'] in ('KEEP', 'KEEP_UNSCORED'):
                conservadas.append(columna)
            elif fila['action'] != 'REMOVE_LOW_SCORE':
                raise ValueError('Acción de filtrado desconocida: ' + fila['action'])
    if not conservadas:
        raise ValueError('No hay columnas conservadas')
    return conservadas, total


def traducir_codon(codon):
    codigo_genetico = {
        'TTT':'F','TTC':'F','TTA':'L','TTG':'L','TCT':'S','TCC':'S','TCA':'S','TCG':'S',
        'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','TGT':'C','TGC':'C','TGA':'*','TGG':'W',
        'CTT':'L','CTC':'L','CTA':'L','CTG':'L','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
        'CAT':'H','CAC':'H','CAA':'Q','CAG':'Q','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
        'ATT':'I','ATC':'I','ATA':'I','ATG':'M','ACT':'T','ACC':'T','ACA':'T','ACG':'T',
        'AAT':'N','AAC':'N','AAA':'K','AAG':'K','AGT':'S','AGC':'S','AGA':'R','AGG':'R',
        'GTT':'V','GTC':'V','GTA':'V','GTG':'V','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
        'GAT':'D','GAC':'D','GAA':'E','GAG':'E','GGT':'G','GGC':'G','GGA':'G','GGG':'G',
        '---':'-'
    }
    return codigo_genetico.get(codon, None)


def simbolo_gen(encabezado):
    if not encabezado:
        return 'NA'
    m = re.search(r'\bgene_symbol:([^\s]+)', encabezado)
    if m:
        return m.group(1)
    m = re.search(r'\|\s*([A-Za-z0-9_-]+)\s*\[', encabezado)
    return m.group(1) if m else 'NA'


def archivo_original(raiz, og, lista_originales=None):
    if lista_originales is not None:
        return lista_originales[og]
    # NUEVO: admite OG6.fa_2, OG22.fa_3, OG6.fa, etc. Si hay más de una
    # versión, se exige resolver la ambigüedad en vez de usar la más reciente.
    patron = re.compile(re.escape(og) + r'\.(?:fa|fasta|faa)(?:_\d+)?$')
    candidatos = [p for p in raiz.glob(og + '.*') if p.is_file() and patron.fullmatch(p.name)]
    if len(candidatos) != 1:
        raise ValueError(f'FASTA original de {og}: {len(candidatos)} candidatos en {raiz}; se requiere exactamente uno')
    return candidatos[0]


def ruta_ctl_archivo(ctl, parametro):
    valor = leer_parametro_ctl(ctl, parametro)
    if not valor:
        raise ValueError('Falta parámetro ' + parametro)
    return ctl.parent / valor


def analizar_og(og, ctl, carpeta_codon, raiz_original, resumen, auditoria, lista_originales=None, prioridad=PRIORIDAD):
    # NUEVO: el antiguo cuerpo principal ahora es una función por OG.
    # Las rutas de seqfile y outfile se recuperan del codeml.ctl real.
    for parametro, esperado in [('cleandata','0'), ('seqtype','1'), ('model','2'),
                                ('NSsites','2'), ('fix_omega','0'), ('icode','0')]:
        if leer_parametro_ctl(ctl, parametro) != esperado:
            raise ValueError(f'Configuración incompatible: {parametro} debe ser {esperado}')
    ruta_paml = ruta_ctl_archivo(ctl, 'seqfile')
    ruta_beb = ruta_ctl_archivo(ctl, 'outfile')
    secuencias, longitud = leer_alineamiento_paml(ruta_paml)
    primera_especie = leer_primera_especie(secuencias)
    referencia_nucleotidos = secuencias[primera_especie]
    posiciones, aminoacidos, probabilidades = leer_beb(ruta_beb, len(secuencias), longitud//3)
    resumen['n_BEB'] = len(posiciones)
    resumen['especie_referencia'] = primera_especie
    conservadas, total = leer_columnas_conservadas(carpeta_codon / f'{og}_column_filter.tsv')
    if longitud != len(conservadas)*3:
        raise ValueError('Longitud nucleotídica no coincide con auditoría')
    alineadas = leer_fasta(carpeta_codon / f'{og}_BestMSA_full_species.fasta')
    if any(len(s) != total for s in alineadas.values()):
        raise ValueError('Longitud BestMSA no coincide con auditoría')
    originales = leer_fasta(archivo_original(raiz_original, og, lista_originales))
    # NUEVO V2: elegir la especie estructural automáticamente por OG.
    especie, encabezado, proteina_alineada, proteina_original, nucleotidos = elegir_especie(
        secuencias, alineadas, originales, prioridad)
    resumen['especie_mapeada'] = especie or 'NA'
    resumen['acceso_proteina'] = encabezado.split()[0] if encabezado else 'NA'
    genes = {simbolo_gen(h).upper() for h in originales} - {'NA'}
    gen = simbolo_gen(encabezado).upper() if encabezado else 'NA'
    if gen == 'NA' and len(genes) == 1:
        gen = next(iter(genes))
    resumen['gen'] = gen
    if especie and especie != 'Humano':
        auditoria.append(f'{og}\tNA\tDestino alternativo: {especie} ({resumen["acceso_proteina"]})')

    resultados = []
    for i in range(len(posiciones)):
        posicion_beb = posiciones[i]
        aminoacido_beb = aminoacidos[i]
        probabilidad = probabilidades[i]
        columna_original = conservadas[posicion_beb-1]
        codon_referencia = recuperar_codon(referencia_nucleotidos, posicion_beb)
        aminoacido_referencia = traducir_codon(codon_referencia)
        # Una sola columna QC: conservar el control de referencia y el de destino.
        fallos = []
        # NUEVO V2: si BEB muestra '-' y PAML contiene '---', los dos concuerdan.
        # No se puede comparar un aminoácido en esa referencia, pero sí validar
        # el residuo de destino. Se informa REF_GAP en vez de OK.
        referencia_gap = aminoacido_beb == '-' and codon_referencia == '---'
        if not referencia_gap:
            if aminoacido_referencia is None or aminoacido_referencia in ('-', '*'):
                fallos.append('Codón de referencia no verificable: ' + codon_referencia)
            elif aminoacido_beb != aminoacido_referencia:
                fallos.append(f'BEB {aminoacido_beb} != referencia {aminoacido_referencia}')
        else:
            auditoria.append(f'{og}\t{posicion_beb}\tBEB y primera secuencia presentan un gap concordante')
        sitio_mapeado = 'NA'
        estado = 'NO_TARGET'
        if especie:
            codon_destino = recuperar_codon(nucleotidos, posicion_beb)
            aminoacido_destino = traducir_codon(codon_destino)
            residuo_bestmsa = proteina_alineada[columna_original-1]
            posicion_destino = calcular_posicion_real(proteina_alineada, columna_original)
            if aminoacido_destino is None or aminoacido_destino == '*':
                fallos.append(f'Codón de {especie} no verificable: {codon_destino}')
            elif aminoacido_destino != residuo_bestmsa:
                fallos.append(f'PAML {especie} {aminoacido_destino} != BestMSA {residuo_bestmsa}')
            if posicion_destino is None:
                estado = 'TARGET_GAP'
            else:
                residuo_original = proteina_original[posicion_destino-1]
                if residuo_original != residuo_bestmsa:
                    fallos.append('BestMSA no coincide con residuo original')
                elif residuo_original not in 'ACDEFGHIKLMNPQRSTVWY':
                    fallos.append('Residuo original no canónico')
                estado = 'REF_GAP' if referencia_gap else 'OK'
                sitio_mapeado = f'{residuo_original}{posicion_destino}'
        if fallos:
            estado = 'CHECK_FAILED'
            sitio_mapeado = 'NA'
            auditoria.append(f'{og}\t{posicion_beb}\t' + '; '.join(fallos))
        resultado = {
            'OG': og, 'gen': gen, 'sitio_BEB': f'{posicion_beb}{aminoacido_beb}',
            'probabilidad': f'{probabilidad:.3f}', 'especie_referencia': primera_especie,
            'columna_BestMSA': columna_original, 'especie_mapeada': especie or 'NA',
            'sitio_mapeado': sitio_mapeado, 'QC': estado
        }
        resultados.append(resultado)
    conteos = Counter(r['QC'] for r in resultados)
    # Solo OK entra en los conteos/listas de mapeos completamente validados.
    # REF_GAP conserva la coordenada en la tabla por sitio para revisión.
    resumen['n_mapeados'] = conteos['OK']
    resumen['sitios_mapeados'] = ', '.join(r['sitio_mapeado'] for r in resultados if r['QC']=='OK') or 'NA'
    if conteos['CHECK_FAILED']:
        resumen['QC'] = 'CHECK_FAILED'
    elif not resultados:
        resumen['QC'] = 'NO_BEB_SITES'
    elif not especie:
        resumen['QC'] = 'NO_TARGET'
    elif conteos['TARGET_GAP']:
        resumen['QC'] = 'TARGET_GAP'
    elif conteos['REF_GAP']:
        resumen['QC'] = 'REF_GAP'
    else:
        resumen['QC'] = 'OK'
    return resultados


def escribir_tsv(ruta, columnas, resultados):
    with ruta.open('w', newline='', encoding='utf-8') as archivo:
        escritor = csv.DictWriter(archivo, fieldnames=columnas, delimiter='\t')
        escritor.writeheader()
        for resultado in resultados:
            escritor.writerow(resultado)


# NUEVO FDR 0.01: ambos scripts usan una única lista de OGs exportada
# del Excel de significancia. No se vuelve a calcular FDR sobre los 30.
LISTA_PSG = Path(__file__).resolve().with_name('OGs_PSG_FDR001.tsv')

def leer_seleccion_psg(ruta, esperados=30):
    seleccion = {}
    with ruta.open(newline='', encoding='utf-8-sig') as archivo:
        lector = csv.DictReader(archivo, delimiter='\t')
        if not {'OG','gen','n_BEB','sitios_BEB'} <= set(lector.fieldnames or []):
            raise ValueError('Columnas faltantes en lista PSG')
        for fila in lector:
            og = fila['OG']
            if not re.fullmatch(r'OG\d+', og) or og in seleccion:
                raise ValueError('OG inválido o duplicado: ' + og)
            sitios = {}
            for entrada in fila['sitios_BEB'].split(';') if fila['sitios_BEB'] else []:
                sitio, pp = entrada.split(':')
                if not re.fullmatch(r'\d+[A-Z?*\-]', sitio) or sitio in sitios or not 0 <= float(pp) <= 1:
                    raise ValueError('Sitio BEB inválido o duplicado: ' + og)
                sitios[sitio] = float(pp)
            if len(sitios) != int(fila['n_BEB']) or not fila['gen'].strip():
                raise ValueError('Lista PSG inconsistente: ' + og)
            seleccion[og] = {'gen': fila['gen'], 'sitios': sitios}
    if len(seleccion) != esperados:
        raise ValueError(f'Lista PSG: {len(seleccion)} OG; esperados: {esperados}')
    return seleccion


def comprobar_sitios_psg(og, filas, seleccion):
    # Validar posiciones, aminoácidos y PP BEB contra el Excel, no solo el total.
    observados = {}
    for fila in filas:
        sitio = fila['sitio_BEB']
        if sitio in observados:
            raise ValueError('Sitio duplicado: ' + og + ' ' + sitio)
        observados[sitio] = float(fila['probabilidad'])
    esperados = seleccion[og]['sitios']
    if set(observados) != set(esperados) or any(abs(observados[s]-esperados[s]) > 1e-6 for s in esperados):
        raise ValueError('Los sitios BEB no coinciden con el Excel: ' + og)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--paml-root', type=Path, help='Directorio alternative/ de la corrida cleandata0')
    parser.add_argument('--codon-root', type=Path, help='Directorio codon_results/')
    parser.add_argument('--original-root', type=Path, help='Directorio con los FASTA originales OG*.fa_N')
    parser.add_argument('--input-list', type=Path, help='Lista exacta de FASTA usada por GUIDANCE3; preferible a buscar por carpeta')
    parser.add_argument('--output-dir', type=Path, default=Path('resultados_mapeo_BEB'))
    parser.add_argument('--expected-ogs', type=int, default=30)
    parser.add_argument('--og-list', type=Path, default=LISTA_PSG, help='Lista PSG del Excel FDR 0.01')
    parser.add_argument('--prioridad', nargs='+', default=PRIORIDAD, help='Etiquetas de especies, orden de preferencia; por defecto Humano Mouse Conejo Perro Gallina Xetro')
    parser.add_argument('--ejemplo', type=Path, help='Prueba con los seis archivos planos de OG6')
    args = parser.parse_args()
    lista_originales = None
    try:
        seleccion = leer_seleccion_psg(args.og_list, args.expected_ogs)
    except (OSError, ValueError, KeyError) as error:
        parser.error(str(error))
    if args.ejemplo:
        if 'OG6' not in seleccion:
            parser.error('OG6 no está en la lista PSG')
        trabajos = [('OG6', args.ejemplo/'codeml.ctl', args.ejemplo)]
        raiz_original = args.ejemplo
        esperados = 1
    else:
        if not (args.paml_root and args.codon_root and (args.original_root or args.input_list)):
            parser.error('Indicar --paml-root, --codon-root y --input-list (o --original-root)')
        for raiz in (args.paml_root, args.codon_root):
            if not raiz.is_dir():
                parser.error('Directorio inexistente: ' + str(raiz))
        # NUEVO: recorrer exclusivamente los OG significativos. Un OG faltante
        # es un error, aunque existan otras carpetas suficientes para llegar a 30.
        faltantes = [og for og in seleccion if not (args.paml_root/og).is_dir() or not (args.codon_root/og).is_dir()]
        if faltantes:
            parser.error('OG seleccionados sin carpeta PAML/codon: ' + ', '.join(faltantes))
        trabajos = [(og, args.paml_root/og/'codeml.ctl', args.codon_root/og) for og in seleccion]
        print('Selección PSG FDR 0.01:', len(trabajos), 'OG')
        raiz_original = args.original_root
        esperados = args.expected_ogs
        # NUEVO: la lista original de GUIDANCE3 identifica los FASTA exactos,
        # incluyendo OG22.fa_3, y permite encontrar las proteínas exactas.
        if args.input_list:
            lista_originales = {}
            try:
                for linea in args.input_list.read_text().splitlines():
                    if not linea.strip():
                        continue
                    archivo = Path(linea.strip())
                    if not archivo.is_absolute():
                        archivo = args.input_list.parent / archivo
                    m = re.match(r'^(OG\d+)\.', archivo.name)
                    if not m:
                        raise ValueError('Entrada no reconocida: ' + linea)
                    og = m.group(1)
                    if og not in seleccion:
                        continue
                    if og in lista_originales:
                        raise ValueError('OG duplicado en input-list: ' + og)
                    lista_originales[og] = archivo
            except (OSError, ValueError) as error:
                parser.error(str(error))
            encontrados = {og for og, _, _ in trabajos}
            if encontrados != set(lista_originales):
                parser.error('OG no coinciden con input-list. Faltantes: ' + str(sorted(set(lista_originales)-encontrados)) + '; extra: ' + str(sorted(encontrados-set(lista_originales))))
        elif not args.original_root.is_dir():
            parser.error('Directorio original inexistente: ' + str(args.original_root))
    # NUEVO: evitar producir silenciosamente una tabla con un universo erróneo.
    if len(trabajos) != esperados:
        parser.error(f'Se encontraron {len(trabajos)} OG; esperados: {esperados}')
    args.output_dir.mkdir(parents=True, exist_ok=True)
    resultados_totales, resumen_ogs, auditoria = [], [], []
    for og, ctl, carpeta_codon in trabajos:
        resumen = {'OG':og, 'gen':'NA', 'especie_referencia':'NA', 'sitios_mapeados':'NA', 'especie_mapeada':'NA',
                   'acceso_proteina':'NA', 'n_BEB':'NA', 'n_mapeados':0, 'QC':'ERROR'}
        try:
            filas_og = analizar_og(og, ctl, carpeta_codon, raiz_original, resumen, auditoria, lista_originales, args.prioridad)
            # NUEVO: verificar los sitios exactos contra la hoja BEB_BH_q001.
            comprobar_sitios_psg(og, filas_og, seleccion)
            # Usar el símbolo del Excel como etiqueta del OG; el acceso y la
            # especie estructural siguen siendo los obtenidos del FASTA real.
            gen_excel = seleccion[og]['gen']
            if resumen['gen'] != gen_excel:
                auditoria.append(f'{og}\tNA\tSímbolo FASTA: {resumen["gen"]}; etiqueta Excel: {gen_excel}')
            resumen['gen'] = gen_excel
            for fila in filas_og:
                fila['gen'] = gen_excel
            resultados_totales.extend(filas_og)
        except (OSError, ValueError, KeyError, IndexError, StopIteration) as error:
            # NUEVO: el error queda registrado y no impide analizar los demás OG.
            resumen['QC'] = 'ERROR'
            auditoria.append(f'{og}\tNA\t{error}')
        resumen_ogs.append(resumen)
        print(og, resumen['QC'], 'BEB:', resumen['n_BEB'], 'mapeados:', resumen['n_mapeados'])
    escribir_tsv(args.output_dir/'BEB_sitios.tsv',
                 ['OG','gen','sitio_BEB','probabilidad','especie_referencia','columna_BestMSA','especie_mapeada','sitio_mapeado','QC'], resultados_totales)
    escribir_tsv(args.output_dir/'BEB_resumen_OG.tsv',
                 ['OG','gen','especie_mapeada','acceso_proteina','especie_referencia','n_BEB','n_mapeados','sitios_mapeados','QC'], resumen_ogs)
    (args.output_dir/'BEB_auditoria.txt').write_text('Lista PSG: '+str(args.og_list)+'\nOG\tposicion_BEB\tdetalle\n' + '\n'.join(auditoria) + ('\n' if auditoria else ''), encoding='utf-8')
    print('OG totales:', len(resumen_ogs), '| Sitios BEB exportados:', len(resultados_totales))
    print('Estados OG:', dict(Counter(r['QC'] for r in resumen_ogs)))
    print('Archivos:', args.output_dir)
    # Salida distinta de cero si hay fallos técnicos: revisar antes de publicar.
    return int(any(r['QC'] in ('ERROR','CHECK_FAILED') for r in resumen_ogs))


if __name__ == '__main__':
    sys.exit(main())

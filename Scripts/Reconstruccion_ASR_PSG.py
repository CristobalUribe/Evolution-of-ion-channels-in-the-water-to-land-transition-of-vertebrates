#!/usr/bin/env python3
"""Integra BEB y ASR de CODEML sin repetir PAML. Python >=3.7.
Colocar junto a Mapeo_BEB_PSG.py (reutiliza sus lectores validados).
"""
import argparse
import csv
import re
from collections import Counter, defaultdict
from pathlib import Path
from Mapeo_BEB_PSG import (leer_parametro_ctl, leer_beb,
    leer_alineamiento_paml, recuperar_codon, traducir_codon,
    leer_seleccion_psg, comprobar_sitios_psg, LISTA_PSG)

# NUEVO: leer árboles Newick simples del pipeline, con etiquetas #1 de PAML.
# Cada nodo guarda los descendientes terminales y su padre. No suponemos
# que todos los OG tengan los mismos números de nodo.
def leer_arbol(texto, numerado=False):
    tokens = re.findall(r'[^\s(),:;]+|[(),:;]', texto)
    i = 0
    nodos = []
    def leer_nodo(padre=None):
        nonlocal i
        nodo = {'padre': padre, 'hijos': [], 'nombre': '', 'marca': ''}
        nodos.append(nodo)
        if tokens[i] == '(':
            i += 1
            while True:
                nodo['hijos'].append(leer_nodo(nodo))
                if tokens[i] == ')':
                    i += 1
                    break
                if tokens[i] != ',':
                    raise ValueError('Newick: se esperaba coma')
                i += 1
        else:
            nodo['nombre'] = tokens[i]
            i += 1
        while i < len(tokens) and tokens[i] not in (',', ')', ';'):
            t = tokens[i]; i += 1
            if t == ':':
                float(tokens[i]); i += 1
            elif t.startswith('#'):
                nodo['marca'] = t
            elif not nodo['nombre']:
                nodo['nombre'] = t
            else:
                raise ValueError('Etiqueta Newick no reconocida: ' + t)
        if nodo['hijos']:
            nodo['hojas'] = frozenset().union(*(h['hojas'] for h in nodo['hijos']))
        else:
            nombre = nodo['nombre']
            if numerado:
                m = re.fullmatch(r'(\d+)_(.+)', nombre)
                if not m:
                    raise ValueError('Hoja rst sin número: ' + nombre)
                nodo['numero'] = int(m[1]); nombre = m[2]
            nodo['hojas'] = frozenset([nombre])
        if numerado and nodo['hijos']:
            nodo['numero'] = int(nodo['nombre'])
        return nodo
    raiz = leer_nodo()
    if tokens[i:] != [';']:
        raise ValueError('Final Newick inesperado')
    hojas = [n for n in nodos if not n['hijos']]
    if len(raiz['hojas']) != len(hojas):
        raise ValueError('Especies duplicadas en árbol')
    return nodos


def obtener_newick(texto):
    inicio = texto.index('(')
    fin = texto.index(';', inicio)
    return texto[inicio:fin+1]


def identificar_rama(ruta, arbol_rst, especies):
    original = leer_arbol(obtener_newick(ruta.read_text()))
    numerado = leer_arbol(arbol_rst, numerado=True)
    if original[0]['hojas'] != set(especies) or numerado[0]['hojas'] != set(especies):
        raise ValueError('Especies del árbol y alineamiento no concuerdan')
    # Exigir la misma topología enraizada; no inferir dirección de una rama rerooted.
    if {n['hojas'] for n in original} != {n['hojas'] for n in numerado}:
        raise ValueError('Topología enraizada diferente entre árbol original y rst')
    for n in numerado:
        if not n['hijos'] and n['numero'] != especies.index(next(iter(n['hojas'])))+1:
            raise ValueError('Numeración de hojas rst incompatible con PAML')
    marcados = [n for n in original if n['marca'] == '#1']
    if len(marcados) != 1 or marcados[0]['padre'] is None or not marcados[0]['hijos']:
        raise ValueError('Se requiere una única rama interna #1')
    objetivo = marcados[0]
    candidatos = [n for n in numerado if n['hojas'] == objetivo['hojas']]
    if len(candidatos) != 1 or candidatos[0]['padre'] is None:
        raise ValueError('No se identificó inequívocamente la rama #1')
    hijo = candidatos[0]; padre = hijo['padre']
    if padre['hojas'] != objetivo['padre']['hojas']:
        raise ValueError('Nodo padre no coincide con árbol original')
    return padre['numero'], hijo['numero']


# NUEVO: PAML informa el codón MAP y el aminoácido MAP marginal por separado.
# No usamos la traducción del codón MAP como sustituto del aminoácido MAP.
PATRON_ESTADO = re.compile(r'([ACGT]{3})\s+([A-Z*])\s+([\d.]+)\s+\(([A-Z*])\s+([\d.]+)\)')
PATRON_EXTANTE = re.compile(r'([A-Z?\-]{3})\s+\(([^()]*)\)')


def leer_rst(ruta, arbol, secuencias, posiciones):
    especies = list(secuencias)
    n = len(especies); largo = len(next(iter(secuencias.values())))//3
    buscadas = set(posiciones)
    estados = {}; reconstruidas = {}; ramas = set(); rama_vista = False
    with ruta.open() as f:
        # Buscar sección ASR y árbol numerado.
        for l in f:
            if 'Ancestral reconstruction by CODONML' in l:
                break
        else:
            raise ValueError('No existe ASR CODONML')
        for l in f:
            if 'tree with node labels' in l:
                break
        else:
            raise ValueError('No existe árbol numerado')
        arbol_rst = ''
        for l in f:
            arbol_rst += l
            if ';' in l: break
        padre, hijo = identificar_rama(arbol, obtener_newick(arbol_rst), especies)
        for l in f:
            m = re.search(r'Nodes\s+(\d+)\s+to\s+(\d+)\s+are ancestral', l)
            if m:
                primero, ultimo = map(int, m.groups()); break
        else:
            raise ValueError('No se encontraron límites de nodos ancestrales')
        if primero != n+1 or not primero <= padre <= ultimo or not primero <= hijo <= ultimo:
            raise ValueError('Numeración ancestral incompatible')
        for l in f:
            if 'Prob of best state at each node' in l: break
        else:
            raise ValueError('No existe tabla marginal ASR')
        anterior = 0
        for l in f:
            if 'Summary of changes along branches' in l: break
            m = re.match(r'^\s*(\d+)\s+\d+\s+', l)
            if not m: continue
            p = int(m[1])
            if p != anterior+1: raise ValueError('Filas marginales fuera de orden')
            anterior = p
            if p not in buscadas: continue
            izq, der = l.split(':', 1)
            extantes = PATRON_EXTANTE.findall(izq)
            anc = PATRON_ESTADO.findall(der)
            if len(extantes) != n or len(anc) != ultimo-primero+1:
                raise ValueError('Número de estados marginales incompatible en sitio '+str(p))
            # Verificar coordenadas con TODAS las secuencias actuales en este sitio.
            for especie, (codon, aa) in zip(especies, extantes):
                if codon != recuperar_codon(secuencias[especie], p):
                    raise ValueError('Codón rst/entrada diferente: '+especie+' sitio '+str(p))
            a, b = anc[padre-primero], anc[hijo-primero]
            for codon, aa_codon, pp_codon, aa, pp_aa in (a,b):
                if traducir_codon(codon) != aa_codon or not 0 <= float(pp_codon) <= float(pp_aa) <= 1:
                    raise ValueError('Estado ancestral inválido en sitio '+str(p))
            estados[p] = (a, b, sum('-' in c for c,_ in extantes))
        if anterior != largo or set(estados) != buscadas:
            raise ValueError('Tabla marginal incompleta o dimensiones incompatibles')
        # Comprobar existencia de la rama en el resumen de cambios. Los cambios
        # codónicos y los estados AA marginales no son necesariamente equivalentes.
        activa = False
        for l in f:
            if 'List of extant and reconstructed sequences' in l: break
            m = re.match(r'\s*Branch\s+\d+:\s+(\d+)\.\.(\d+)', l)
            if m:
                activa = tuple(map(int,m.groups())) == (padre,hijo)
                rama_vista |= activa
            elif activa:
                m = re.match(r'\s*(\d+)\s+([ACGT]{3})\s+\(.*?\)\s*->\s*([ACGT]{3})', l)
                if m and int(m[1]) in buscadas:
                    ramas.add((int(m[1]),m[2],m[3]))
        else:
            raise ValueError('Falta lista de secuencias reconstruidas')
        if not rama_vista: raise ValueError('La rama no aparece en resumen de cambios')
        # Verificar los codones MAP contra la secuencia ancestral reconstruida.
        # Formato secuencial de rst: una línea por nodo, codones separados por espacios.
        for l in f:
            m = re.match(r'\s*node\s*#\s*(\d+)\s+(.+)', l)
            if m and int(m[1]) in (padre,hijo):
                seq = ''.join(m[2].split())
                if len(seq) != largo*3: raise ValueError('Longitud de secuencia ancestral incorrecta')
                reconstruidas[int(m[1])] = seq
                if len(reconstruidas)==2: break
        if set(reconstruidas) != {padre,hijo}: raise ValueError('Faltan secuencias de los nodos')
        for p,(a,b,gaps) in estados.items():
            for nodo, estado in ((padre,a),(hijo,b)):
                if recuperar_codon(reconstruidas[nodo],p) != estado[0]:
                    raise ValueError('Codón marginal y secuencia reconstruida no coinciden')
            if a[0] != b[0] and (p,a[0],b[0]) not in ramas:
                raise ValueError('Cambio codónico no coincide con resumen de rama en sitio '+str(p))
    return padre,hijo,estados


def escribir(ruta, filas, columnas):
    with ruta.open('w', newline='') as f:
        w=csv.DictWriter(f,fieldnames=columnas,delimiter='\t'); w.writeheader(); w.writerows(filas)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--paml-root', type=Path, required=True)
    ap.add_argument('--beb-sitios', type=Path, required=True)
    ap.add_argument('--output-dir', type=Path, required=True)
    ap.add_argument('--expected-ogs', type=int, default=30)
    ap.add_argument('--og-list', type=Path, default=LISTA_PSG, help='Misma lista PSG usada para el mapeo')
    ap.add_argument('--og', help='Procesar únicamente un OG como piloto')
    ap.add_argument('--threshold', type=float, default=.95)
    args=ap.parse_args()
    if not 0 <= args.threshold <= 1: ap.error('Umbral inválido')
    try:
        seleccion = leer_seleccion_psg(args.og_list, args.expected_ogs)
    except (OSError, ValueError, KeyError) as error:
        ap.error(str(error))
    if args.og and args.og not in seleccion:
        ap.error('OG piloto no seleccionado en Excel')
    with args.beb_sitios.open(newline='') as f:
        lector=csv.DictReader(f,delimiter='\t'); columnas=lector.fieldnames
        requeridas={'OG','gen','sitio_BEB','probabilidad','especie_referencia','especie_mapeada','sitio_mapeado','QC'}
        if not requeridas <= set(columnas or []): ap.error('Se requiere BEB_sitios.tsv de la versión v2')
        por_og=defaultdict(list)
        for fila in lector: por_og[fila['OG']].append(fila)
    # NUEVO: no recorrer los 166 OG. Usar exactamente la misma lista del mapeo.
    if set(por_og) - set(seleccion):
        ap.error('La tabla BEB contiene OG no seleccionados; ejecutar primero Mapeo_BEB_PSG.py')
    nombres = [args.og] if args.og else list(seleccion)
    ogs = [args.paml_root/og for og in nombres]
    if any(not d.is_dir() for d in ogs):
        ap.error('Faltan carpetas PAML: '+', '.join(d.name for d in ogs if not d.is_dir()))
    # Verificar el conjunto exacto de sitios esperado por el Excel (incluye OG sin BEB).
    try:
        for og in nombres:
            comprobar_sitios_psg(og, por_og.get(og, []), seleccion)
            if any(fila['gen'] != seleccion[og]['gen'] for fila in por_og.get(og, [])):
                raise ValueError('Etiqueta génica no coincide con Excel: '+og)
    except (ValueError, KeyError) as error:
        ap.error(str(error))
    extras=['nodo_previo','nodo_posterior','AA_previo','PP_previo','AA_posterior','PP_posterior','cambio_ASR','confianza_ASR','gaps_alineamiento','QC_ASR']
    filas=[]; detalles=[]; resumen=[]; errores=[]
    for d in ogs:
        base=por_og.get(d.name,[]); nuevas=[]; nuevos_det=[]
        try:
            ctl=d/'codeml.ctl'
            for k,v in {'seqtype':'1','model':'2','NSsites':'2','fix_omega':'0','cleandata':'0','icode':'0','RateAncestor':'1'}.items():
                if leer_parametro_ctl(ctl,k)!=v: raise ValueError('Configuración incompatible: '+k)
            seq, largo=leer_alineamiento_paml(d/(d.name+'_G3_LINSI.paml'))
            ps,aas,pps=leer_beb(d/(d.name+'.output'),len(seq),largo//3)
            datos={p:(a,pp) for p,a,pp in zip(ps,aas,pps)}
            sitios={}
            for r in base:
                m=re.fullmatch(r'(\d+)([A-Z*?\-])',r['sitio_BEB'])
                if not m: raise ValueError('Formato sitio_BEB inesperado: '+r['sitio_BEB'])
                p=int(m[1]); a=m[2]
                if p in sitios or p not in datos or datos[p][0]!=a or abs(datos[p][1]-float(r['probabilidad']))>1e-6 or r['especie_referencia']!=next(iter(seq)):
                    raise ValueError('Tabla BEB no coincide con salida actual')
                sitios[p]=r
            if set(sitios)!=set(ps): raise ValueError('Sitios BEB faltantes en tabla')
            if not ps:
                estado='NO_BEB_SITES'
            else:
                padre,hijo,estados=leer_rst(d/'rst',d/'arbol.tree',seq,ps)
                for p in ps:
                    a,b,gaps=estados[p]
                    alta=min(float(a[4]),float(b[4]))>=args.threshold
                    r=dict(sitios[p],nodo_previo=padre,nodo_posterior=hijo,AA_previo=a[3],PP_previo=a[4],AA_posterior=b[3],PP_posterior=b[4],cambio_ASR=a[3]+'>'+b[3] if a[3]!=b[3] else 'SIN_CAMBIO_NETO',confianza_ASR='HIGH' if alta else 'BELOW_THRESHOLD',gaps_alineamiento=gaps,QC_ASR='OK')
                    nuevas.append(r)
                    nuevos_det.append(dict(r,codon_previo=a[0],PP_codon_previo=a[2],AA_codon_previo=a[1],codon_posterior=b[0],PP_codon_posterior=b[2],AA_codon_posterior=b[1]))
                estado='OK'
            filas.extend(nuevas); detalles.extend(nuevos_det)
        except Exception as e:
            estado='ERROR'; errores.append(d.name+'\t'+str(e))
            for r in base:
                fila=dict(r,QC_ASR='ERROR'); filas.append(fila); detalles.append(fila)
        resumen.append({'OG':d.name,'n_BEB_tabla':len(base),'n_ASR_OK':len(nuevas) if estado=='OK' else 0,'n_cambios':sum(r['cambio_ASR']!='SIN_CAMBIO_NETO' for r in nuevas) if estado=='OK' else 0,'n_alta_confianza':sum(r['confianza_ASR']=='HIGH' for r in nuevas) if estado=='OK' else 0,'QC_ASR':estado})
        print(d.name,estado,'BEB:',len(base),flush=True)
    args.output_dir.mkdir(parents=True,exist_ok=True)
    escribir(args.output_dir/'BEB_ASR_resultados.tsv',filas,columnas+extras)
    escribir(args.output_dir/'BEB_ASR_detalle.tsv',detalles,columnas+extras+['codon_previo','PP_codon_previo','AA_codon_previo','codon_posterior','PP_codon_posterior','AA_codon_posterior'])
    escribir(args.output_dir/'ASR_resumen_OG.tsv',resumen,['OG','n_BEB_tabla','n_ASR_OK','n_cambios','n_alta_confianza','QC_ASR'])
    (args.output_dir/'ASR_auditoria.txt').write_text('Lista PSG: '+str(args.og_list)+'\nUmbral marginal por nodo: '+str(args.threshold)+'\n'+'\n'.join(errores)+'\n')
    print('OG:',len(ogs),'Estados:',dict(Counter(r['QC_ASR'] for r in resumen)),'Sitios:',len(filas),'ASR OK:',sum(r['QC_ASR']=='OK' for r in filas))
    return 1 if errores else 0

if __name__=='__main__':
    raise SystemExit(main())

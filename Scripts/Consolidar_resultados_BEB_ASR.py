#!/usr/bin/env python3
"""Unifica las tablas de mapeo/ASR y reconstruye los filtros 155 -> 84 -> 54.
No requiere Excel. Usa la lista de OG/sitios seleccionados del estudio.
No recalcula PAML ni altera probabilidades o coordenadas.
"""
import argparse
import csv
import re
from collections import Counter, defaultdict
from pathlib import Path
from Mapeo_BEB_PSG import leer_seleccion_psg, comprobar_sitios_psg

def leer(ruta):
    with ruta.open(newline='', encoding='utf-8-sig') as f:
        return list(csv.DictReader(f, delimiter='\t'))

def guardar(ruta, filas, campos):
    with ruta.open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=campos, delimiter='\t')
        w.writeheader(); w.writerows(filas)

def variante(sitio, estado):
    if not re.fullmatch(r'[A-Z]\d+', sitio or ''):
        return 'NA'
    return 'Original' if sitio[0] == estado else sitio + estado

def leer_mle_paml(ruta):
    texto=ruta.read_text()
    campos=['proportion','background w','foreground w']
    nombres=['proportion','omega_background','omega_foreground']
    datos={}
    for etiqueta,nombre in zip(campos,nombres):
        matches=re.findall(r'^\s*'+re.escape(etiqueta)+r'\s+([^\n]+)$',texto,re.M)
        if len(matches)!=1 or len(matches[0].split())!=4:
            raise ValueError('MLE no inequívocos: '+str(ruta)+' '+etiqueta)
        for cl,v in zip(('0','1','2a','2b'),matches[0].split()):
            datos[nombre+'_'+cl]=float(v)
    return datos

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mapping-dir',type=Path,required=True)
    p.add_argument('--asr-dir',type=Path,required=True)
    p.add_argument('--og-list',type=Path,required=True)
    p.add_argument('--output-dir',type=Path,required=True)
    p.add_argument('--expected-ogs',type=int,default=30)
    fuente=p.add_mutually_exclusive_group()
    fuente.add_argument('--paml-root',type=Path,help='Carpeta alternative, para extraer MLE')
    fuente.add_argument('--mle-tsv',type=Path,help='MLE históricos ya exportados')
    a=p.parse_args()
    seleccion=leer_seleccion_psg(a.og_list,a.expected_ogs)
    sr=leer(a.mapping_dir/'BEB_resumen_OG.tsv')
    ar=leer(a.asr_dir/'ASR_resumen_OG.tsv')
    if len(sr)!=len(seleccion) or len(ar)!=len(seleccion):
        raise ValueError('Resumen no tiene todos los OG seleccionados')
    s={r['OG']:r for r in sr}; asr={r['OG']:r for r in ar}
    if set(s)!=set(seleccion) or set(asr)!=set(seleccion):
        raise ValueError('OG de resumen y selección no coinciden')
    filas=leer(a.asr_dir/'BEB_ASR_detalle.tsv')
    mapeadas=leer(a.mapping_dir/'BEB_sitios.tsv')
    key=lambda r: (r['OG'],r['sitio_BEB'])
    m={key(r):r for r in mapeadas}
    if len(m)!=len(mapeadas) or len({key(r) for r in filas})!=len(filas) or {key(r) for r in filas}!=set(m):
        raise ValueError('Sitios duplicados/faltantes o discordantes')
    por_og=defaultdict(list); out=[]; conservadores=[]
    for r in filas:
        og=r['OG']
        if og not in seleccion or r['gen']!=seleccion[og]['gen']:
            raise ValueError('OG/gen ajeno a selección')
        for k,v in m[key(r)].items():
            if r[k]!=v:
                raise ValueError('ASR y mapeo no coinciden: '+str(key(r))+' '+k)
        if r['QC_ASR']!='OK' or r['QC'] not in ('OK','TARGET_GAP','REF_GAP'):
            raise ValueError('Revisar QC antes de consolidar: '+str(key(r)))
        aa,bb=r['AA_previo'],r['AA_posterior']
        pa,pb=float(r['PP_previo']),float(r['PP_posterior'])
        gaps=int(r['gaps_alineamiento'])
        if not (0<=pa<=1 and 0<=pb<=1 and gaps>=0):
            raise ValueError('PP o gaps inválidos')
        cambio=aa!=bb; alta=cambio and min(pa,pb)>=.95
        c84=alta and r['QC']=='OK'; c54=c84 and gaps==0
        if c54 and s[og]['acceso_proteina'] in ('','NA'):
            raise ValueError('Candidato sin acceso proteico: '+og)
        row=dict(r,acceso_proteina=s[og]['acceso_proteina'],
                 candidato_alta_confianza='SI' if c84 else 'NO',
                 candidato_sin_gaps='SI' if c54 else 'NO',
                 variante_previa=variante(r['sitio_mapeado'],aa) if r['QC']=='OK' else 'NA',
                 variante_posterior=variante(r['sitio_mapeado'],bb) if r['QC']=='OK' else 'NA')
        out.append(row); por_og[og].append(row)
        if c54: conservadores.append(row)
    resumen=[]
    for og, info in seleccion.items():
        rr=por_og[og]
        comprobar_sitios_psg(og,rr,seleccion)
        if s[og]['gen']!=info['gen'] or int(s[og]['n_BEB'])!=len(rr) or int(asr[og]['n_BEB_tabla'])!=len(rr):
            raise ValueError('Resumen no concuerda con datos de '+og)
        if int(asr[og]['n_ASR_OK'])!=len(rr):
            raise ValueError('ASR no completado para '+og)
        resumen.append(dict(OG=og,gen=info['gen'],especie_mapeada=s[og]['especie_mapeada'],
            acceso_proteina=s[og]['acceso_proteina'],especie_referencia=s[og]['especie_referencia'],
            n_BEB=len(rr),n_mapeados=sum(r['QC']=='OK' for r in rr),
            n_cambio_ancestral=sum(r['AA_previo']!=r['AA_posterior'] for r in rr),
            n_cambio_PP095=sum(r['AA_previo']!=r['AA_posterior'] and min(float(r['PP_previo']),float(r['PP_posterior']))>=.95 for r in rr),
            n_candidatos_alta_confianza=sum(r['candidato_alta_confianza']=='SI' for r in rr),
            n_candidatos_sin_gaps=sum(r['candidato_sin_gaps']=='SI' for r in rr),
            QC_mapeo=s[og]['QC'],QC_ASR=asr[og]['QC_ASR']))
    if a.paml_root:
        for r in resumen:
            r.update(leer_mle_paml(a.paml_root/r['OG']/(r['OG']+'.output')))
    elif a.mle_tsv:
        mm=leer(a.mle_tsv); mle={r['OG']:r for r in mm}
        if len(mm)!=len(mle) or set(mle)!=set(seleccion):
            raise ValueError('Tabla MLE incompatible')
        for r in resumen:
            x=mle[r['OG']]
            if x['gen']!=r['gen'] or int(x['n_BEB_excel'])!=r['n_BEB']:
                raise ValueError('MLE y BEB discordantes: '+r['OG'])
            r.update({k:v for k,v in x.items() if k not in ('OG','gen','n_BEB_excel')})
    a.output_dir.mkdir(parents=True,exist_ok=True)
    campos=list(out[0]) if out else []
    guardar(a.output_dir/'03_BEB_ASR_todos_sitios.tsv',out,campos)
    guardar(a.output_dir/'04_candidatos_estructura.tsv',conservadores,campos)
    guardar(a.output_dir/'02_resumen_BEB_ASR_OG.tsv',resumen,list(resumen[0]))
    print('OG:',len(resumen),'BEB:',len(out),'QC:',dict(Counter(r['QC'] for r in out)))
    print('Cambios:',sum(r['n_cambio_ancestral'] for r in resumen),'PP>=.95:',sum(r['n_cambio_PP095'] for r in resumen),'QC+PP:',sum(r['n_candidatos_alta_confianza'] for r in resumen),'Sin gaps:',len(conservadores))
    print('Especies mapeadas:',dict(Counter(r['especie_mapeada'] for r in conservadores)))
if __name__=='__main__':
    main()

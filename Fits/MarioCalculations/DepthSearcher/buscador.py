import subprocess
import numpy as np
import os

def crear_archivo_fresco(params, p1_central):
    """Genera el archivo pshifts.in usando los parámetros proporcionados."""
    plantilla = f"""Resonance finder                                                     
NAMELIST
 &FRESCO hcm=0.05 rmatch=100.000 jtmin={params['jtmin']} 
     jtmax={params['jtmax']} pset={params['pset']} cutl=0.00 
     cutr=-10.00 cutc=0.00 ips=0.0000 it0=1 iter=1 
     nnu=24 chans=1 listcc=1 treneg=1 
     smats=4  xstabl=2 
     elab(1:4)= {params['elab1']}  {params['elab2']}  0  0 nlab(1:3)= {params['nlab1']}  0  0 
      /
 &PARTITION namep='{params['namep']}' massp={params['massp']} zp={params['zp']} namet='{params['namet']}' 
     masst={params['masst']} zt={params['zt']}  nex=1  /
 &STATES jp={params['jp']} bandp={params['bandp']} cpot=3 jt={params['jt']} bandt={params['bandt']}  /
 &partition /
 &POT Kp=3 type=0 ap={params['ap']} at={params['at']} rc={params['rc']} /
 &POT kp=3 type=1 shape={params['shape']} p1={p1_central} p2={params['p2']} p3={params['p3']}  /
 &POT kp=3 type=3 shape={params['shape']} p1={params['p1_so']} p2={params['p2']} p3={params['p3']} /
 &pot / 
 &overlap / 
 &coupling / 
"""
    with open("pshifts.in", "w") as f:
        f.write(plantilla)

def evaluar_potencial(p1_central, params):
    """Calcula la resonancia o la longitud de dispersión y su energía asociada."""
    crear_archivo_fresco(params, p1_central)
    
    with open("pshifts.in", "r") as f_in, open("pshifts.out", "w") as f_out:
        subprocess.run(["fres32"], stdin=f_in, stdout=f_out)
        
    if not os.path.exists("fort.45"):
        return None, None
        
    energias_lista = []
    desfases_lista = []
    
    with open("fort.45", "r") as f:
        for linea in f:
            partes = linea.split()
            if len(partes) >= 2:
                try:
                    energia = float(partes[0])
                    desfase = float(partes[1])
                    energias_lista.append(energia)
                    desfases_lista.append(desfase)
                except ValueError:
                    continue
                    
    if len(energias_lista) < 25: 
        return None, None
        
    energias = np.array(energias_lista)
    desfases_brutos_grados = np.array(desfases_lista)
    desfases_rad = np.unwrap(desfases_brutos_grados * np.pi / 180.0)
    
    # =========================================================================
    # RAMA 1: CÁLCULO DE LONGITUD DE DISPERSIÓN (Para ondas S)
    # =========================================================================
    if params.get('modo_busqueda') == 'longitud_dispersion':
        N = params.get('N_puntos_fit', 10)
        
        # Aislar los primeros N puntos
        E_fit = energias[:N]
        delta_fit = desfases_rad[:N]
        
        # Evitar división por cero en caso de que delta sea exactamente 0
        tan_delta = np.tan(delta_fit)
        tan_delta[tan_delta == 0] = 1e-15 
        
        # y = sqrt(E) * cotg(delta) = sqrt(E) / tg(delta)
        y_fit = np.sqrt(E_fit) / tan_delta
        
        # Ajuste lineal y = m*E + b. polyfit devuelve [pendiente, ordenada_origen]
        coeficientes = np.polyfit(E_fit, y_fit, 1)
        m = coeficientes[0]
        b = coeficientes[1]
        
        # NUEVO: Cálculo del coeficiente de correlación
        # np.corrcoef devuelve una matriz 2x2, tomamos el valor fuera de la diagonal
        #r_val = np.corrcoef(E_fit, y_fit)[0, 1]
        #r2_val = r_val**2
        
        # NUEVO: Imprimir los resultados del ajuste
        #print(f"  [FIT DEBUG p1={p1_central:.4f}] y = {m:.4e}*E + {b:.4e} | r = {r_val:.5f} | R^2 = {r2_val:.5f}")
        
        if b == 0:
            return None, None
            
        # Aplicamos tu fórmula física
        masa_p = params['massp']
        masa_t = params['masst']
        masa_reducida = (masa_p * masa_t) / (masa_p + masa_t)
        
        constante_fisica = 197.327 / (np.sqrt(931.494) * np.sqrt(2 * masa_reducida))
        longitud_dispersion = -(1.0 / b) * constante_fisica
        
        # NUEVO: Cálculo de la energía correspondiente usando tu fórmula exacta
        energia_correspondiente = (197.327**2) / (2 * 931.494 * masa_reducida * (longitud_dispersion**2))
        
        # Devolvemos la longitud y la energía calculada
        return longitud_dispersion, energia_correspondiente

    # =========================================================================
    # RAMA 2: CÁLCULO DE RESONANCIA (Ondas l > 0)
    # =========================================================================
    else: 
        desfases_suaves_grados = desfases_rad * 180.0 / np.pi
        salto_total_grados = np.max(desfases_suaves_grados) - np.min(desfases_suaves_grados)
        
        if salto_total_grados < params.get('salto_fase_minimo', 60.0):
            return None, None
            
        derivada_rad = np.zeros_like(desfases_rad)
        derivada_rad[1:-1] = (desfases_rad[2:] - desfases_rad[:-2]) / (energias[2:] - energias[:-2])
        derivada_rad[0] = (desfases_rad[1] - desfases_rad[0]) / (energias[1] - energias[0])
        derivada_rad[-1] = (desfases_rad[-1] - desfases_rad[-2]) / (energias[-1] - energias[-2])
        
        longitud_ventana = 20
        kernel = np.ones(longitud_ventana) / longitud_ventana
        derivada_suavizada_rad = np.convolve(derivada_rad, kernel, mode='valid')
        
        desfase_inicio = longitud_ventana // 2
        desfase_fin = desfase_inicio + len(derivada_suavizada_rad)
        energias_validas = energias[desfase_inicio:desfase_fin]
        
        indice_maximo = np.argmax(derivada_suavizada_rad)
        energia_calculada = energias_validas[indice_maximo]
        pendiente_maxima_rad = derivada_suavizada_rad[indice_maximo]
        
        pendiente_minima_rad = params.get('pendiente_minima', 10.0) * np.pi / 180.0
        
        if pendiente_maxima_rad < pendiente_minima_rad:
            return None, None
            
        anchura = 2.0 / pendiente_maxima_rad
        return energia_calculada, anchura


def realizar_barrido(params, p1_inicial, p1_final, paso):
    """Realiza un barrido lineal e imprime los resultados dinámicamente."""
    modo = params.get('modo_busqueda', 'resonancia')
    
    if modo == 'longitud_dispersion':
        # NUEVO: Forzar siempre un valor negativo para buscar estados virtuales
        objetivo = -abs(params['longitud_objetivo'])
        unidad = "fm"
        print(f"MODO ONDA S: Buscando estado virtual (long. disp. negativa) cerca de {objetivo} {unidad}")
    else:
        objetivo = params['energia_objetivo']
        unidad = "MeV"
        print(f"MODO RESONANCIA: Buscando pico cerca de {objetivo} {unidad}")
        
    print(f"Barrido de p1 desde {p1_inicial} hasta {p1_final} (pasos de {paso})\n")
    
    valores_p1 = np.arange(p1_inicial, p1_final + paso/2, paso)
    resultados = []
    
    for p1 in valores_p1:
        val1, val2 = evaluar_potencial(p1, params)
        
        if val1 is not None:
            diferencia = abs(val1 - objetivo)
            resultados.append((p1, val1, val2, diferencia))
            
            if modo == 'longitud_dispersion':
                print(f"Evaluado p1={p1:.4f} -> Longitud: {val1:.4f} {unidad} | Energía corresp.: {val2:.6f} MeV (Dif: {diferencia:.4f})")
            else:
                print(f"Evaluado p1={p1:.4f} -> Resonancia en: {val1:.4f} {unidad} | Gamma: {val2:.6f} MeV (Dif: {diferencia:.4f})")
        else:
            print(f"Evaluado p1={p1:.4f} -> Sin resultados válidos para este modo.")
            
    if not resultados:
        print("\nNo se encontró NINGÚN resultado válido en todo este barrido.")
        return
        
    resultados.sort(key=lambda x: x[3])
    
    print("\n" + "="*65)
    print(" LOS 3 POTENCIALES MÁS CERCANOS AL OBJETIVO")
    print("="*65)
    
    top_n = min(3, len(resultados))
    for i in range(top_n):
        mejor_p1, mejor_val1, mejor_val2, mejor_dif = resultados[i]
        print(f"{i+1}. Profundidad (p1): {mejor_p1:.4f} MeV")
        if modo == 'longitud_dispersion':
            print(f"   Longitud obtenida: {mejor_val1:.4f} {unidad}")
            print(f"   Energía corresp. : {mejor_val2:.6f} MeV")
        else:
            print(f"   Energía obtenida : {mejor_val1:.4f} {unidad}")
            print(f"   Anchura (Gamma)  : {mejor_val2:.6f} MeV")
        print(f"   Error a objetivo : {mejor_dif:.4f} {unidad}\n")

# ==========================================
# CONFIGURACIÓN DEL USUARIO Y EJECUCIÓN
# ==========================================
if __name__ == "__main__":
    parametros_sistema = {
        # FRESCO
        'jtmin': 3.5, 'jtmax': 3.5, 'pset': -1,
        'elab1': 0.01, 'elab2': 2.01, 'nlab1': 1000,
        
        # PARTITION (Basado en tu archivo pshifts.in)
        'namep': 'n', 'massp': 1.00866, 'zp': 0,
        'namet': '7Li', 'masst': 7.041, 'zt': 3,
        
        # STATES
        'jp': 0.5, 'bandp': 1, 'jt': 0.0, 'bandt': 1,
        
        # POTENTIAL GEOMETRY
        'ap': 7, 'at': 0, 'rc': 1.250,
        'shape': 0, 'p2': 1.25, 'p3': 0.65,
        'p1_so': 6.0, 
        
        # ----------------------------------------------------
        # NUEVOS CONTROLES DE BÚSQUEDA
        # Cambia 'modo_busqueda' a 'resonancia' o 'longitud_dispersion'
        # ----------------------------------------------------
        'modo_busqueda': 'resonancia',  
        
        # Parámetros para modo resonancia
        'energia_objetivo': 0.967,
        'salto_fase_minimo': 60.0,  # <--- NUEVO: Solo detecta resonancias si el desfase cambia al menos 60 grados
        'pendiente_minima': 5.0,  # <--- NUEVO: Exige que el desfase suba rápido (grados/MeV)
        # Parámetros para modo longitud_dispersion
        'longitud_objetivo': 13.7, # Longitud de dispersión deseada (en fm)
        'N_puntos_fit': 30        # Cuántos puntos de baja energía usar para el ajuste lineal    
}
    
realizar_barrido(
        params=parametros_sistema,
        p1_inicial=135.0,   
        p1_final=136,     
        paso=0.05           
    )

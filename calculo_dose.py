"""
Motor de cálculo de doses equivalentes nos órgãos (H_T) e dose efetiva (E) em µSv,
com propagação de incertezas, extraído diretamente das 7 planilhas PHITS/ICRP 103
(Co-60, Cs-134, Mn-54, Na-22, Sc-46, Ta-182 e Zn-65) para brinco e colar.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

DATA_PATH = Path(__file__).parent / "dados_phits.json"

RADIONUCLIDEOS = ["Co-60", "Cs-134", "Mn-54", "Na-22", "Sc-46", "Ta-182", "Zn-65"]

# Fatores de ponderação tecidual ICRP 103 (ordem idêntica às planilhas Q3:Q17)
ORGAOS_ICRP103: list[tuple[str, str, float]] = [
    ("Red Bone Marrow", "Medula Óssea Vermelha (Red Bone Marrow)", 0.12),
    ("Colon", "Cólon (Colon)", 0.12),
    ("Lung", "Pulmão (Lung)", 0.12),
    ("Stomach", "Estômago (Stomach)", 0.12),
    ("Breast", "Mama (Breast)", 0.12),
    ("Remainder Tissues", "Tecidos Restantes (Remainder Tissues)", 0.12),
    ("Gonads", "Gônadas / Ovários (Gonads)", 0.08),
    ("Bladder", "Bexiga Urinária (Bladder)", 0.04),
    ("Oesophagus", "Esôfago (Oesophagus)", 0.04),
    ("Liver", "Fígado (Liver)", 0.04),
    ("Thyroid", "Tireoide (Thyroid)", 0.04),
    ("Bone Surface", "Superfície Óssea (Bone Surface)", 0.01),
    ("Brain", "Cérebro (Brain)", 0.01),
    ("Salivary Glands", "Glândulas Salivares (Salivary Glands)", 0.01),
    ("Skin", "Pele (Skin)", 0.01),
]

# 13 tecidos restantes (Remainder Tissues — fantoma feminino ICRP 110)
ORGAOS_REMAINDER: list[tuple[str, str]] = [
    ("Adrenals", "Suprarrenais (Adrenals)"),
    ("ET region", "Região Extratorácica (ET region)"),
    ("Gall Bladder", "Vesícula Biliar (Gall Bladder)"),
    ("Heart", "Coração (Heart)"),
    ("Kidneys", "Rins (Kidneys)"),
    ("Lymph Nodes", "Linfonodos (Lymph Nodes)"),
    ("Muscle", "Músculo (Muscle)"),
    ("Oral Mucosa", "Mucosa Oral (Oral Mucosa)"),
    ("Pancreas", "Pâncreas (Pancreas)"),
    ("Small Intestine", "Intestino Delgado (Small Intestine)"),
    ("Spleen", "Baço (Spleen)"),
    ("Thymus", "Timo (Thymus)"),
    ("Uterus", "Útero (Uterus)"),
]

TEMPO_PIOR_CENARIO_S = 60 * 60 * 24 * 365  # 31.536.000 s/ano (24 h/dia, 365 dias/ano)
TEMPO_MELHOR_CENARIO_S = 60 * 60 * 3 * 30  # 324.000 s/ano (3 h/dia, 30 dias/ano)

_CACHE_DADOS: dict[str, Any] | None = None


def carregar_dados() -> dict[str, Any]:
    """Carrega e mantém em cache o arquivo dados_phits.json."""
    global _CACHE_DADOS
    if _CACHE_DADOS is None:
        with DATA_PATH.open("r", encoding="utf-8") as f:
            _CACHE_DADOS = json.load(f)
    return _CACHE_DADOS


def calcular_dose_geometria(
    radionuclideo: str,
    geometria: str,
    atividade_especifica_bq_g: float,
    massa_gema_g: float | None = None,
    incerteza_gama_rel: float | None = None,
    tempo_exposicao_s: float = TEMPO_PIOR_CENARIO_S,
    usar_denominador_endos_corrigido: bool = False,
    excluir_l101_incerteza_pulmao: bool = False,
    usar_mn54_fotons_literatura: bool = False,
) -> dict[str, Any]:
    """
    Calcula dose efetiva (E) e doses equivalentes nos órgãos (H_T) em µSv
    (com suas incertezas absolutas em µSv) para um radionuclídeo e uma geometria
    ('brinco' ou 'colar').

    Parâmetros
    ----------
    radionuclideo : str
        Um de: 'Co-60', 'Cs-134', 'Mn-54', 'Na-22', 'Sc-46', 'Ta-182', 'Zn-65'.
    geometria : str
        'brinco' ou 'colar'.
    atividade_especifica_bq_g : float
        Atividade específica de entrada em Bq/g.
    massa_gema_g : float | None
        Massa da gema em gramas. Se None, usa a massa de referência extraída
        das planilhas (Gema T7_1: 0,083615495 g).
    incerteza_gama_rel : float | None
        Incerteza relativa da espectrometria gama (fração, ex.: 0.05059 para 5,06%).
        Se None, usa o padrão das planilhas (0,6 / 11,86 ≈ 5,059%).
    tempo_exposicao_s : float
        Tempo de exposição em segundos (padrão: pior cenário = 31.536.000 s/ano).
    usar_denominador_endos_corrigido : bool
        Se False (padrão), reproduz fielmente a fórmula da planilha RBM onde
        Bone Surface divide por E46 (899,1 g). Se True, divide por D46 (407,5 g).
    excluir_l101_incerteza_pulmao : bool
        Se False (padrão), reproduz fielmente N99 da planilha (inclui L101).
        Se True, usa apenas L97..L100 para a incerteza do pulmão.
    usar_mn54_fotons_literatura : bool
        Se False (padrão), usa fotons/dec da planilha Mn-54 (1,999796).
        Se True, usa ~0,99976 fótons/decaimento (834,8 keV do Mn-54).
    """
    dados = carregar_dados()
    meta = dados["metadata"]
    nuc_data = dados["radionuclides"][radionuclideo]
    geom_data = nuc_data["geometries"][geometria]

    if massa_gema_g is None:
        massa_gema_g = float(meta["massa_gema_referencia_g"])
    if incerteza_gama_rel is None:
        incerteza_gama_rel = float(meta["incerteza_gama_padrao_rel"])

    inc_fixa = float(meta["incerteza_fixa_rel"])  # 0.01 (1%)
    fotons_por_dec = float(nuc_data["fotons_por_dec"])
    if radionuclideo == "Mn-54" and usar_mn54_fotons_literatura:
        fotons_por_dec = 0.99976

    atividade_bq = max(0.0, float(atividade_especifica_bq_g)) * float(massa_gema_g)

    # Mapear índices de linha da planilha (3..139) -> massa, dose/foton, erro PHITS
    mass = {item["row"]: float(item["mass_g"]) for item in dados["sub_organs"]}
    dose_foton_list = geom_data["dose_por_foton"]
    erro_phits_list = geom_data["erro_phits"]

    H_rate: dict[int, float] = {}
    I_rel: dict[int, float] = {}
    for idx, row in enumerate(range(3, 140)):
        e_val = float(dose_foton_list[idx])
        f_val = float(erro_phits_list[idx])
        H_rate[row] = e_val * fotons_por_dec * atividade_bq
        I_rel[row] = math.sqrt(f_val**2 + incerteza_gama_rel**2 + inc_fixa**2)

    def composto(rows: list[int]) -> tuple[float, float]:
        tot_m = sum(mass[r] for r in rows)
        j_vals = [H_rate[r] * (mass[r] / tot_m) for r in rows]
        l_vals = [j_vals[i] * I_rel[r] for i, r in enumerate(rows)]
        return sum(j_vals), math.sqrt(sum(x**2 for x in l_vals))

    # Região ET (linhas 5, 6, 101) — necessário também para L101 se modo fiel
    et_m = mass[5] + mass[6] + mass[101]
    l101 = H_rate[101] * (mass[101] / et_m) * I_rel[101]

    # Pulmão (linhas 97, 98, 99, 100)
    lung_rows = [97, 98, 99, 100]
    lung_m = sum(mass[r] for r in lung_rows)
    lung_j = [H_rate[r] * (mass[r] / lung_m) for r in lung_rows]
    lung_l = [lung_j[i] * I_rel[r] for i, r in enumerate(lung_rows)]
    lung_ht = sum(lung_j)
    lung_var = sum(x**2 for x in lung_l) + (0.0 if excluir_l101_incerteza_pulmao else l101**2)
    lung_sd = math.sqrt(lung_var)

    # Medula Óssea Vermelha (RBM) e Superfície Óssea (Bone Surface / ENDOS)
    total_rbm_m = float(meta["total_rbm_mass_g"])
    total_endos_m = float(meta["total_endos_mass_g"])
    denom_bs = total_endos_m if usar_denominador_endos_corrigido else total_rbm_m

    rbm_ht = 0.0
    rbm_var = 0.0
    bs_ht = 0.0
    bs_var = 0.0
    for bone in dados["rbm_bones"]:
        r = int(bone["main_row"])
        m_rbm = float(bone["rbm_mass_g"])
        m_endos = float(bone["endos_mass_g"])
        if m_rbm > 0.0:
            j_rbm = H_rate[r] * (m_rbm / total_rbm_m)
            rbm_ht += j_rbm
            rbm_var += (j_rbm * I_rel[r]) ** 2
        if m_endos > 0.0:
            j_bs = H_rate[r] * (m_endos / denom_bs)
            bs_ht += j_bs
            bs_var += (j_bs * I_rel[r]) ** 2
    rbm_sd = math.sqrt(rbm_var)
    bs_sd = math.sqrt(bs_var)

    # 13 tecidos restantes (Remainder Tissues)
    rem_raw: dict[str, tuple[float, float]] = {
        "Adrenals": composto([3, 4]),
        "ET region": composto([5, 6, 101]),
        "Gall Bladder": (H_rate[71], H_rate[71] * I_rel[71]),
        "Heart": composto([88, 89]),
        "Kidneys": composto([90, 91, 92, 93, 94, 95]),
        "Lymph Nodes": composto([102, 103, 104, 105, 106]),
        "Muscle": composto([107, 108, 109, 110]),
        "Oral Mucosa": composto([7, 8]),
        "Pancreas": (H_rate[114], H_rate[114] * I_rel[114]),
        "Small Intestine": (H_rate[75], H_rate[75] * I_rel[75]),
        "Spleen": (H_rate[127], H_rate[127] * I_rel[127]),
        "Thymus": (H_rate[129], H_rate[129] * I_rel[129]),
        "Uterus": (H_rate[137], H_rate[137] * I_rel[137]),
    }
    rem_ht = sum(v[0] for v in rem_raw.values()) / 13.0
    rem_sd = math.sqrt(sum(v[1] ** 2 for v in rem_raw.values())) / 13.0

    # 15 órgãos ICRP 103 (em Sv/s)
    orgaos_raw: dict[str, tuple[float, float]] = {
        "Red Bone Marrow": (rbm_ht, rbm_sd),
        "Colon": composto([77, 79, 81, 83, 85, 87]),
        "Lung": (lung_ht, lung_sd),
        "Stomach": (H_rate[73], H_rate[73] * I_rel[73]),
        "Breast": composto([63, 64, 65, 66]),
        "Remainder Tissues": (rem_ht, rem_sd),
        "Gonads": composto([112, 113]),
        "Bladder": (H_rate[135], H_rate[135] * I_rel[135]),
        "Oesophagus": (H_rate[111], H_rate[111] * I_rel[111]),
        "Liver": (H_rate[96], H_rate[96] * I_rel[96]),
        "Thyroid": (H_rate[130], H_rate[130] * I_rel[130]),
        "Bone Surface": (bs_ht, bs_sd),
        "Brain": (H_rate[62], H_rate[62] * I_rel[62]),
        "Salivary Glands": composto([120, 121]),
        "Skin": composto([122, 123, 124, 125, 139]),
    }

    fator_uSv = tempo_exposicao_s * 1e6  # converte Sv/s -> µSv no período

    orgaos_out: dict[str, dict[str, Any]] = {}
    eff_rate = 0.0
    eff_var_rate = 0.0

    for chave, rotulo, wt in ORGAOS_ICRP103:
        ht_rate, ht_sd_rate = orgaos_raw[chave]
        e_contrib_rate = wt * ht_rate
        e_contrib_sd_rate = wt * ht_sd_rate
        eff_rate += e_contrib_rate
        eff_var_rate += e_contrib_sd_rate**2

        orgaos_out[chave] = {
            "orgao": chave,
            "rotulo": rotulo,
            "wT": wt,
            "ht_sv_s": ht_rate,
            "ht_sd_sv_s": ht_sd_rate,
            "ht_uSv": ht_rate * fator_uSv,
            "ht_sd_uSv": ht_sd_rate * fator_uSv,
            "e_contrib_uSv": e_contrib_rate * fator_uSv,
            "e_contrib_sd_uSv": e_contrib_sd_rate * fator_uSv,
        }

    eff_sd_rate = math.sqrt(eff_var_rate)

    remainder_out: dict[str, dict[str, Any]] = {}
    for chave, rotulo in ORGAOS_REMAINDER:
        ht_rate, ht_sd_rate = rem_raw[chave]
        remainder_out[chave] = {
            "orgao": chave,
            "rotulo": rotulo,
            "ht_sv_s": ht_rate,
            "ht_sd_sv_s": ht_sd_rate,
            "ht_uSv": ht_rate * fator_uSv,
            "ht_sd_uSv": ht_sd_rate * fator_uSv,
        }

    return {
        "radionuclideo": radionuclideo,
        "geometria": geometria,
        "atividade_especifica_bq_g": float(atividade_especifica_bq_g),
        "massa_gema_g": float(massa_gema_g),
        "atividade_bq": atividade_bq,
        "incerteza_gama_rel": float(incerteza_gama_rel),
        "tempo_exposicao_s": float(tempo_exposicao_s),
        "dose_efetiva_sv_s": eff_rate,
        "incerteza_efetiva_sv_s": eff_sd_rate,
        "dose_efetiva_uSv": eff_rate * fator_uSv,
        "incerteza_efetiva_uSv": eff_sd_rate * fator_uSv,
        "incerteza_relativa": (eff_sd_rate / eff_rate) if eff_rate > 0 else 0.0,
        "orgaos": orgaos_out,
        "remainder": remainder_out,
    }


def combinar_resultados(
    resultados: list[dict[str, Any]],
    rotulo_radionuclideo: str,
    rotulo_geometria: str,
) -> dict[str, Any]:
    """
    Soma doses e propaga incertezas em quadratura (sqrt(sum(sd^2))) para:
      - Brinco + Colar juntos (de um mesmo radionuclídeo)
      - Somatória de todos os radionuclídeos (para Brinco, Colar ou Ambos)
    """
    if not resultados:
        raise ValueError("Lista de resultados vazia.")

    tempo_s = resultados[0]["tempo_exposicao_s"]
    fator_uSv = tempo_s * 1e6

    orgaos_comb: dict[str, dict[str, Any]] = {}
    eff_rate = 0.0
    eff_var_rate = 0.0

    for chave, rotulo, wt in ORGAOS_ICRP103:
        ht_rate = sum(r["orgaos"][chave]["ht_sv_s"] for r in resultados)
        ht_sd_rate = math.sqrt(sum(r["orgaos"][chave]["ht_sd_sv_s"] ** 2 for r in resultados))
        e_contrib_rate = wt * ht_rate
        e_contrib_sd_rate = wt * ht_sd_rate
        eff_rate += e_contrib_rate
        eff_var_rate += e_contrib_sd_rate**2

        orgaos_comb[chave] = {
            "orgao": chave,
            "rotulo": rotulo,
            "wT": wt,
            "ht_sv_s": ht_rate,
            "ht_sd_sv_s": ht_sd_rate,
            "ht_uSv": ht_rate * fator_uSv,
            "ht_sd_uSv": ht_sd_rate * fator_uSv,
            "e_contrib_uSv": e_contrib_rate * fator_uSv,
            "e_contrib_sd_uSv": e_contrib_sd_rate * fator_uSv,
        }

    eff_sd_rate = math.sqrt(eff_var_rate)

    rem_comb: dict[str, dict[str, Any]] = {}
    for chave, rotulo in ORGAOS_REMAINDER:
        ht_rate = sum(r["remainder"][chave]["ht_sv_s"] for r in resultados)
        ht_sd_rate = math.sqrt(sum(r["remainder"][chave]["ht_sd_sv_s"] ** 2 for r in resultados))
        rem_comb[chave] = {
            "orgao": chave,
            "rotulo": rotulo,
            "ht_sv_s": ht_rate,
            "ht_sd_sv_s": ht_sd_rate,
            "ht_uSv": ht_rate * fator_uSv,
            "ht_sd_uSv": ht_sd_rate * fator_uSv,
        }

    return {
        "radionuclideo": rotulo_radionuclideo,
        "geometria": rotulo_geometria,
        "tempo_exposicao_s": tempo_s,
        "dose_efetiva_sv_s": eff_rate,
        "incerteza_efetiva_sv_s": eff_sd_rate,
        "dose_efetiva_uSv": eff_rate * fator_uSv,
        "incerteza_efetiva_uSv": eff_sd_rate * fator_uSv,
        "incerteza_relativa": (eff_sd_rate / eff_rate) if eff_rate > 0 else 0.0,
        "orgaos": orgaos_comb,
        "remainder": rem_comb,
    }


def calcular_tudo(
    atividades_especificas: dict[str, float],
    massa_brinco_g: float | None = None,
    massa_colar_g: float | None = None,
    incertezas_gama_rel: dict[str, float] | None = None,
    tempo_exposicao_s: float = TEMPO_PIOR_CENARIO_S,
    usar_denominador_endos_corrigido: bool = False,
    excluir_l101_incerteza_pulmao: bool = False,
    usar_mn54_fotons_literatura: bool = False,
) -> dict[str, Any]:
    """
    Calcula para todos os radionuclídeos:
      - brinco
      - colar
      - brinco + colar (juntos)
    e também a somatória de todos os radionuclídeos para brinco, colar e ambos.
    """
    por_radionuclideo: dict[str, dict[str, Any]] = {}
    lista_brinco: list[dict[str, Any]] = []
    lista_colar: list[dict[str, Any]] = []
    lista_ambos: list[dict[str, Any]] = []

    for nuc in RADIONUCLIDEOS:
        a_esp = float(atividades_especificas.get(nuc, 0.0))
        inc_rel = None if incertezas_gama_rel is None else incertezas_gama_rel.get(nuc)

        res_brinco = calcular_dose_geometria(
            radionuclideo=nuc,
            geometria="brinco",
            atividade_especifica_bq_g=a_esp,
            massa_gema_g=massa_brinco_g,
            incerteza_gama_rel=inc_rel,
            tempo_exposicao_s=tempo_exposicao_s,
            usar_denominador_endos_corrigido=usar_denominador_endos_corrigido,
            excluir_l101_incerteza_pulmao=excluir_l101_incerteza_pulmao,
            usar_mn54_fotons_literatura=usar_mn54_fotons_literatura,
        )
        res_colar = calcular_dose_geometria(
            radionuclideo=nuc,
            geometria="colar",
            atividade_especifica_bq_g=a_esp,
            massa_gema_g=massa_colar_g,
            incerteza_gama_rel=inc_rel,
            tempo_exposicao_s=tempo_exposicao_s,
            usar_denominador_endos_corrigido=usar_denominador_endos_corrigido,
            excluir_l101_incerteza_pulmao=excluir_l101_incerteza_pulmao,
            usar_mn54_fotons_literatura=usar_mn54_fotons_literatura,
        )
        res_ambos = combinar_resultados([res_brinco, res_colar], nuc, "brinco + colar")

        por_radionuclideo[nuc] = {
            "brinco": res_brinco,
            "colar": res_colar,
            "ambos": res_ambos,
        }
        lista_brinco.append(res_brinco)
        lista_colar.append(res_colar)
        lista_ambos.append(res_ambos)

    totais = {
        "brinco": combinar_resultados(lista_brinco, "TOTAL", "brinco"),
        "colar": combinar_resultados(lista_colar, "TOTAL", "colar"),
        "ambos": combinar_resultados(lista_ambos, "TOTAL", "brinco + colar"),
    }

    return {
        "por_radionuclideo": por_radionuclideo,
        "totais": totais,
    }

"""
Aplicativo Streamlit — Cálculo de Dose Efetiva e Doses Equivalentes em Órgãos (µSv)
para gemas irradiadas usadas como Brinco, Colar e Brinco + Colar.

Baseado nas simulações PHITS (fantoma feminino ICRP 110 / fatores wT ICRP 103)
das planilhas Excel dos radionuclídeos: Co-60, Cs-134, Mn-54, Na-22, Sc-46, Ta-182 e Zn-65.
"""

from __future__ import annotations

import pandas as pd
import streamlit as st

from calculo_dose import (
    ORGAOS_ICRP103,
    ORGAOS_REMAINDER,
    RADIONUCLIDEOS,
    TEMPO_MELHOR_CENARIO_S,
    TEMPO_PIOR_CENARIO_S,
    calcular_tudo,
    carregar_dados,
)

st.set_page_config(
    page_title="Cálculo de Dose Efetiva — Gemas (Brinco e Colar)",
    page_icon="💎",
    layout="wide",
)


def fmt_val_sd(valor: float, incerteza: float, casas: int = 4) -> str:
    """Formata 'valor ± incerteza' adaptando notação científica para valores muito pequenos."""
    if valor == 0.0 and incerteza == 0.0:
        return "0"
    if 0 < abs(valor) < 1e-3:
        return f"{valor:.3e} ± {incerteza:.3e}"
    return f"{valor:.{casas}f} ± {incerteza:.{casas}f}"


def montar_tabela_resumo_radionuclideos(resultado: dict) -> pd.DataFrame:
    linhas = []
    for nuc in RADIONUCLIDEOS:
        b = resultado["por_radionuclideo"][nuc]["brinco"]
        c = resultado["por_radionuclideo"][nuc]["colar"]
        a = resultado["por_radionuclideo"][nuc]["ambos"]
        linhas.append(
            {
                "Radionuclídeo": nuc,
                "Ativ. Esp. (Bq/g)": b["atividade_especifica_bq_g"],
                "Brinco (µSv)": b["dose_efetiva_uSv"],
                "Incerteza Brinco (µSv)": b["incerteza_efetiva_uSv"],
                "Brinco (µSv ± σ)": fmt_val_sd(b["dose_efetiva_uSv"], b["incerteza_efetiva_uSv"]),
                "Colar (µSv)": c["dose_efetiva_uSv"],
                "Incerteza Colar (µSv)": c["incerteza_efetiva_uSv"],
                "Colar (µSv ± σ)": fmt_val_sd(c["dose_efetiva_uSv"], c["incerteza_efetiva_uSv"]),
                "Brinco + Colar (µSv)": a["dose_efetiva_uSv"],
                "Incerteza Ambos (µSv)": a["incerteza_efetiva_uSv"],
                "Brinco + Colar (µSv ± σ)": fmt_val_sd(
                    a["dose_efetiva_uSv"], a["incerteza_efetiva_uSv"]
                ),
            }
        )

    tb = resultado["totais"]["brinco"]
    tc = resultado["totais"]["colar"]
    ta = resultado["totais"]["ambos"]
    linhas.append(
        {
            "Radionuclídeo": "TOTAL (Somatória)",
            "Ativ. Esp. (Bq/g)": sum(
                resultado["por_radionuclideo"][n]["brinco"]["atividade_especifica_bq_g"]
                for n in RADIONUCLIDEOS
            ),
            "Brinco (µSv)": tb["dose_efetiva_uSv"],
            "Incerteza Brinco (µSv)": tb["incerteza_efetiva_uSv"],
            "Brinco (µSv ± σ)": fmt_val_sd(tb["dose_efetiva_uSv"], tb["incerteza_efetiva_uSv"]),
            "Colar (µSv)": tc["dose_efetiva_uSv"],
            "Incerteza Colar (µSv)": tc["incerteza_efetiva_uSv"],
            "Colar (µSv ± σ)": fmt_val_sd(tc["dose_efetiva_uSv"], tc["incerteza_efetiva_uSv"]),
            "Brinco + Colar (µSv)": ta["dose_efetiva_uSv"],
            "Incerteza Ambos (µSv)": ta["incerteza_efetiva_uSv"],
            "Brinco + Colar (µSv ± σ)": fmt_val_sd(
                ta["dose_efetiva_uSv"], ta["incerteza_efetiva_uSv"]
            ),
        }
    )
    return pd.DataFrame(linhas)


def montar_tabela_orgaos(res_brinco: dict, res_colar: dict, res_ambos: dict) -> pd.DataFrame:
    linhas = []
    for chave, rotulo, wt in ORGAOS_ICRP103:
        ob = res_brinco["orgaos"][chave]
        oc = res_colar["orgaos"][chave]
        oa = res_ambos["orgaos"][chave]
        linhas.append(
            {
                "Órgão / Tecido (ICRP 103)": rotulo,
                "wT": wt,
                "H_T Brinco (µSv ± σ)": fmt_val_sd(ob["ht_uSv"], ob["ht_sd_uSv"]),
                "H_T Colar (µSv ± σ)": fmt_val_sd(oc["ht_uSv"], oc["ht_sd_uSv"]),
                "H_T Brinco + Colar (µSv ± σ)": fmt_val_sd(oa["ht_uSv"], oa["ht_sd_uSv"]),
                "H_T Brinco (µSv)": ob["ht_uSv"],
                "σ Brinco (µSv)": ob["ht_sd_uSv"],
                "H_T Colar (µSv)": oc["ht_uSv"],
                "σ Colar (µSv)": oc["ht_sd_uSv"],
                "H_T Ambos (µSv)": oa["ht_uSv"],
                "σ Ambos (µSv)": oa["ht_sd_uSv"],
            }
        )
    return pd.DataFrame(linhas)


def montar_tabela_remainder(res_brinco: dict, res_colar: dict, res_ambos: dict) -> pd.DataFrame:
    linhas = []
    for chave, rotulo in ORGAOS_REMAINDER:
        rb = res_brinco["remainder"][chave]
        rc = res_colar["remainder"][chave]
        ra = res_ambos["remainder"][chave]
        linhas.append(
            {
                "Órgão Restante (Remainder)": rotulo,
                "H_T Brinco (µSv ± σ)": fmt_val_sd(rb["ht_uSv"], rb["ht_sd_uSv"]),
                "H_T Colar (µSv ± σ)": fmt_val_sd(rc["ht_uSv"], rc["ht_sd_uSv"]),
                "H_T Brinco + Colar (µSv ± σ)": fmt_val_sd(ra["ht_uSv"], ra["ht_sd_uSv"]),
                "H_T Brinco (µSv)": rb["ht_uSv"],
                "σ Brinco (µSv)": rb["ht_sd_uSv"],
                "H_T Colar (µSv)": rc["ht_uSv"],
                "σ Colar (µSv)": rc["ht_sd_uSv"],
                "H_T Ambos (µSv)": ra["ht_uSv"],
                "σ Ambos (µSv)": ra["ht_sd_uSv"],
            }
        )
    return pd.DataFrame(linhas)


def montar_csv_completo(resultado: dict) -> str:
    """Gera CSV completo com dose efetiva e todos os órgãos para todos os radionuclídeos + total."""
    linhas = []
    grupos = [(nuc, resultado["por_radionuclideo"][nuc]) for nuc in RADIONUCLIDEOS]
    grupos.append(("TOTAL (Somatória)", resultado["totais"]))

    for nome_nuc, grupo in grupos:
        for geom_key, geom_nome in [
            ("brinco", "Brinco"),
            ("colar", "Colar"),
            ("ambos", "Brinco + Colar"),
        ]:
            r = grupo[geom_key]
            linhas.append(
                {
                    "Radionuclideo": nome_nuc,
                    "Geometria": geom_nome,
                    "Tipo": "Dose Efetiva (E)",
                    "Orgao": "Corpo Inteiro",
                    "wT": 1.0,
                    "Dose_uSv": r["dose_efetiva_uSv"],
                    "Incerteza_uSv": r["incerteza_efetiva_uSv"],
                }
            )
            for chave, rotulo, wt in ORGAOS_ICRP103:
                o = r["orgaos"][chave]
                linhas.append(
                    {
                        "Radionuclideo": nome_nuc,
                        "Geometria": geom_nome,
                        "Tipo": "Dose Equivalente (H_T)",
                        "Orgao": rotulo,
                        "wT": wt,
                        "Dose_uSv": o["ht_uSv"],
                        "Incerteza_uSv": o["ht_sd_uSv"],
                    }
                )
            for chave, rotulo in ORGAOS_REMAINDER:
                o = r["remainder"][chave]
                linhas.append(
                    {
                        "Radionuclideo": nome_nuc,
                        "Geometria": geom_nome,
                        "Tipo": "Dose Equivalente (Remainder)",
                        "Orgao": rotulo,
                        "wT": 0.12 / 13.0,
                        "Dose_uSv": o["ht_uSv"],
                        "Incerteza_uSv": o["ht_sd_uSv"],
                    }
                )
    return pd.DataFrame(linhas).to_csv(index=False)


# ---------------------------------------------------------------------------
# Interface Principal
# ---------------------------------------------------------------------------
dados = carregar_dados()
meta = dados["metadata"]
massa_ref_g = float(meta["massa_gema_referencia_g"])
inc_gama_padrao_pct = float(meta["incerteza_gama_padrao_rel"]) * 100.0

st.title("💎 Calculadora de Dose Efetiva e Dose Equivalente em Órgãos")
st.caption(
    "Baseada nas simulações PHITS (ICRP 110 / ICRP 103) para **Brinco**, **Colar** e **Brinco + Colar**. "
    "Informe apenas a **atividade específica (Bq/g)** de cada radionuclídeo."
)

# Inicializar valores de sessão com os exemplos das planilhas na primeira carga
for nuc in RADIONUCLIDEOS:
    key = f"atv_{nuc}"
    if key not in st.session_state:
        st.session_state[key] = float(dados["radionuclides"][nuc]["planilha_atv_esp_bq_g"])

# ---------------------------------------------------------------------------
# Barra Lateral — Parâmetros Opcionais (padrões idênticos às planilhas)
# ---------------------------------------------------------------------------
with st.sidebar:
    st.header("⚙️ Parâmetros do Cálculo")

    cenario_label = st.radio(
        "Cenário de exposição principal (tabelas detalhadas):",
        options=[
            "Pior cenário (24 h/dia × 365 dias/ano)",
            "Melhor cenário (3 h/dia × 30 dias/ano)",
            "Personalizado",
        ],
        index=0,
    )
    if cenario_label.startswith("Pior"):
        tempo_s = float(TEMPO_PIOR_CENARIO_S)
        rotulo_periodo = "µSv/ano (Pior cenário: 24h × 365d)"
    elif cenario_label.startswith("Melhor"):
        tempo_s = float(TEMPO_MELHOR_CENARIO_S)
        rotulo_periodo = "µSv/ano (Melhor cenário: 3h × 30d)"
    else:
        col_h, col_d = st.columns(2)
        horas_dia = col_h.number_input("Horas/dia", min_value=0.0, max_value=24.0, value=8.0, step=1.0)
        dias_ano = col_d.number_input("Dias/ano", min_value=0.0, max_value=365.0, value=365.0, step=1.0)
        tempo_s = horas_dia * dias_ano * 3600.0
        rotulo_periodo = f"µSv/ano ({horas_dia:g}h/dia × {dias_ano:g}d/ano)"

    st.divider()
    st.subheader("Massa da Gema")
    st.caption(
        f"Nas planilhas (Gema T7_1), a conversão Bq/g → Bq usa **m = {massa_ref_g:.6f} g** "
        "(ex.: 11,86 Bq/g → 0,99168 Bq; 0,83 Bq/g → 0,06940 Bq)."
    )
    modo_massa = st.radio(
        "Massa utilizada na conversão (Bq/g → Bq):",
        options=[
            f"Referência das planilhas ({massa_ref_g:.6f} g)",
            "1,0 g (dose por 1 Bq/g em 1 g)",
            "Personalizada",
        ],
        index=0,
    )
    if modo_massa.startswith("Referência"):
        massa_brinco_g = massa_ref_g
        massa_colar_g = massa_ref_g
    elif modo_massa.startswith("1,0 g"):
        massa_brinco_g = 1.0
        massa_colar_g = 1.0
    else:
        massa_igual = st.checkbox("Mesma massa para brinco e colar", value=True)
        if massa_igual:
            m_val = st.number_input(
                "Massa da gema (g)", min_value=0.0001, value=massa_ref_g, format="%.6f"
            )
            massa_brinco_g = m_val
            massa_colar_g = m_val
        else:
            massa_brinco_g = st.number_input(
                "Massa no brinco (g)", min_value=0.0001, value=massa_ref_g, format="%.6f"
            )
            massa_colar_g = st.number_input(
                "Massa no colar (g)", min_value=0.0001, value=massa_ref_g, format="%.6f"
            )

    st.divider()
    st.subheader("Incerteza da Espectrometria Gama")
    modo_inc = st.radio(
        "Incerteza relativa da atividade:",
        options=[
            "Padrão das planilhas (5,06% geral; 54,22% Sc-46)",
            "Valor relativo único (%)",
            "Informar incerteza por radionuclídeo (%)",
        ],
        index=0,
    )
    incertezas_gama_rel: dict[str, float] = {}
    if modo_inc.startswith("Padrão"):
        for nuc in RADIONUCLIDEOS:
            incertezas_gama_rel[nuc] = float(dados["radionuclides"][nuc]["planilha_inc_gama_rel"])
    elif modo_inc.startswith("Valor relativo"):
        pct_unico = st.number_input(
            "Incerteza relativa gama (%)",
            min_value=0.0,
            max_value=200.0,
            value=round(inc_gama_padrao_pct, 2),
            step=0.5,
        )
        for nuc in RADIONUCLIDEOS:
            incertezas_gama_rel[nuc] = pct_unico / 100.0
    else:
        for nuc in RADIONUCLIDEOS:
            padrao_nuc = float(dados["radionuclides"][nuc]["planilha_inc_gama_rel"]) * 100.0
            pct = st.number_input(
                f"Incerteza {nuc} (%)",
                min_value=0.0,
                max_value=200.0,
                value=round(padrao_nuc, 2),
                step=0.5,
                key=f"inc_{nuc}",
            )
            incertezas_gama_rel[nuc] = pct / 100.0

    with st.expander("🔍 Opções de auditoria das planilhas"):
        st.caption(
            "O deslocamento acidental da linha 38 em Co-60(brinco) já é corrigido automaticamente. "
            "Os demais ajustes abaixo são opcionais (desmarcados = idêntico às planilhas):"
        )
        usar_endos_corrigido = st.checkbox(
            "Bone Surface: usar massa total do endósteo (407,5 g) em vez de RBM (899,1 g)",
            value=False,
        )
        excluir_l101_pulmao = st.checkbox(
            "Pulmão: remover termo extra L101 da incerteza N99",
            value=False,
        )
        usar_mn54_lit = st.checkbox(
            "Mn-54: usar 0,99976 fótons/dec (literatura) em vez de 1,9998 (planilha)",
            value=False,
        )

# ---------------------------------------------------------------------------
# Entrada de Atividade Específica (Bq/g)
# ---------------------------------------------------------------------------
st.subheader("1. Entrada — Atividade Específica (Bq/g)")

col_btn1, col_btn2, _ = st.columns([1.4, 1, 3])
if col_btn1.button("📋 Carregar valores das planilhas (Gema T7_1)", use_container_width=True):
    for nuc in RADIONUCLIDEOS:
        st.session_state[f"atv_{nuc}"] = float(
            dados["radionuclides"][nuc]["planilha_atv_esp_bq_g"]
        )
    st.rerun()

if col_btn2.button("🧹 Zerar todos", use_container_width=True):
    for nuc in RADIONUCLIDEOS:
        st.session_state[f"atv_{nuc}"] = 0.0
    st.rerun()

cols_in = st.columns(len(RADIONUCLIDEOS))
atividades_especificas: dict[str, float] = {}
for idx, nuc in enumerate(RADIONUCLIDEOS):
    atividades_especificas[nuc] = cols_in[idx].number_input(
        f"{nuc} (Bq/g)",
        min_value=0.0,
        step=0.1,
        format="%.4f",
        key=f"atv_{nuc}",
    )

# ---------------------------------------------------------------------------
# Execução dos Cálculos
# ---------------------------------------------------------------------------
kwargs_comuns = dict(
    atividades_especificas=atividades_especificas,
    massa_brinco_g=massa_brinco_g,
    massa_colar_g=massa_colar_g,
    incertezas_gama_rel=incertezas_gama_rel,
    usar_denominador_endos_corrigido=usar_endos_corrigido,
    excluir_l101_incerteza_pulmao=excluir_l101_pulmao,
    usar_mn54_fotons_literatura=usar_mn54_lit,
)

res_selecionado = calcular_tudo(tempo_exposicao_s=tempo_s, **kwargs_comuns)
res_pior = calcular_tudo(tempo_exposicao_s=TEMPO_PIOR_CENARIO_S, **kwargs_comuns)
res_melhor = calcular_tudo(tempo_exposicao_s=TEMPO_MELHOR_CENARIO_S, **kwargs_comuns)

# ---------------------------------------------------------------------------
# Cartões de Resumo — Somatória de Todos os Radionuclídeos
# ---------------------------------------------------------------------------
st.divider()
st.subheader("2. Dose Efetiva Total — Somatória de Todos os Radionuclídeos")

c_pior, c_melhor = st.columns(2)
with c_pior:
    st.markdown("**Pior cenário (24 h/dia × 365 dias/ano)**")
    m1, m2, m3 = st.columns(3)
    tp_b = res_pior["totais"]["brinco"]
    tp_c = res_pior["totais"]["colar"]
    tp_a = res_pior["totais"]["ambos"]
    m1.metric("Brinco", fmt_val_sd(tp_b["dose_efetiva_uSv"], tp_b["incerteza_efetiva_uSv"]), "µSv/ano")
    m2.metric("Colar", fmt_val_sd(tp_c["dose_efetiva_uSv"], tp_c["incerteza_efetiva_uSv"]), "µSv/ano")
    m3.metric(
        "Brinco + Colar",
        fmt_val_sd(tp_a["dose_efetiva_uSv"], tp_a["incerteza_efetiva_uSv"]),
        "µSv/ano",
    )

with c_melhor:
    st.markdown("**Melhor cenário (3 h/dia × 30 dias/ano)**")
    m4, m5, m6 = st.columns(3)
    tm_b = res_melhor["totais"]["brinco"]
    tm_c = res_melhor["totais"]["colar"]
    tm_a = res_melhor["totais"]["ambos"]
    m4.metric("Brinco", fmt_val_sd(tm_b["dose_efetiva_uSv"], tm_b["incerteza_efetiva_uSv"]), "µSv/ano")
    m5.metric("Colar", fmt_val_sd(tm_c["dose_efetiva_uSv"], tm_c["incerteza_efetiva_uSv"]), "µSv/ano")
    m6.metric(
        "Brinco + Colar",
        fmt_val_sd(tm_a["dose_efetiva_uSv"], tm_a["incerteza_efetiva_uSv"]),
        "µSv/ano",
    )

st.info(f"Exibindo tabelas detalhadas abaixo em **{rotulo_periodo}**.")

# ---------------------------------------------------------------------------
# Abas de Resultados Detalhados
# ---------------------------------------------------------------------------
tab_resumo, tab_orgaos_total, tab_por_nuc = st.tabs(
    [
        "📊 Resumo por Radionuclídeo e Somatória",
        "🫀 Doses Equivalentes nos Órgãos (Somatória Total)",
        "☢️ Detalhamento por Radionuclídeo (Órgãos e Efetiva)",
    ]
)

with tab_resumo:
    df_resumo = montar_tabela_resumo_radionuclideos(res_selecionado)
    st.dataframe(
        df_resumo[
            [
                "Radionuclídeo",
                "Ativ. Esp. (Bq/g)",
                "Brinco (µSv ± σ)",
                "Colar (µSv ± σ)",
                "Brinco + Colar (µSv ± σ)",
            ]
        ],
        use_container_width=True,
        hide_index=True,
    )

    df_plot = df_resumo[df_resumo["Radionuclídeo"] != "TOTAL (Somatória)"].set_index("Radionuclídeo")[
        ["Brinco (µSv)", "Colar (µSv)", "Brinco + Colar (µSv)"]
    ]
    if df_plot.values.sum() > 0:
        st.markdown("#### Comparação das Doses Efetivas por Radionuclídeo (µSv)")
        st.bar_chart(df_plot)

    st.download_button(
        label="⬇️ Baixar relatório completo (CSV)",
        data=montar_csv_completo(res_selecionado),
        file_name="doses_efetivas_e_equivalentes_uSv.csv",
        mime="text/csv",
    )

with tab_orgaos_total:
    st.markdown("#### Dose Equivalente ($H_T$) em cada órgão ICRP 103 — Somatória de todos os radionuclídeos")
    df_org_tot = montar_tabela_orgaos(
        res_selecionado["totais"]["brinco"],
        res_selecionado["totais"]["colar"],
        res_selecionado["totais"]["ambos"],
    )
    st.dataframe(
        df_org_tot[
            [
                "Órgão / Tecido (ICRP 103)",
                "wT",
                "H_T Brinco (µSv ± σ)",
                "H_T Colar (µSv ± σ)",
                "H_T Brinco + Colar (µSv ± σ)",
            ]
        ],
        use_container_width=True,
        hide_index=True,
    )

    with st.expander("Ver os 13 Tecidos Restantes (Remainder Tissues) — Somatória Total"):
        df_rem_tot = montar_tabela_remainder(
            res_selecionado["totais"]["brinco"],
            res_selecionado["totais"]["colar"],
            res_selecionado["totais"]["ambos"],
        )
        st.dataframe(
            df_rem_tot[
                [
                    "Órgão Restante (Remainder)",
                    "H_T Brinco (µSv ± σ)",
                    "H_T Colar (µSv ± σ)",
                    "H_T Brinco + Colar (µSv ± σ)",
                ]
            ],
            use_container_width=True,
            hide_index=True,
        )

with tab_por_nuc:
    sub_tabs = st.tabs(RADIONUCLIDEOS)
    for sub_tab, nuc in zip(sub_tabs, RADIONUCLIDEOS):
        with sub_tab:
            grupo = res_selecionado["por_radionuclideo"][nuc]
            rb, rc, ra = grupo["brinco"], grupo["colar"], grupo["ambos"]

            st.markdown(
                f"### {nuc} — Atividade específica: **{rb['atividade_especifica_bq_g']:.4f} Bq/g** "
                f"(Atividade: {rb['atividade_bq']:.5f} Bq no brinco / {rc['atividade_bq']:.5f} Bq no colar)"
            )

            k1, k2, k3 = st.columns(3)
            k1.metric(
                "Dose Efetiva — Brinco",
                fmt_val_sd(rb["dose_efetiva_uSv"], rb["incerteza_efetiva_uSv"]),
                f"σ rel = {rb['incerteza_relativa']*100:.2f}%",
            )
            k2.metric(
                "Dose Efetiva — Colar",
                fmt_val_sd(rc["dose_efetiva_uSv"], rc["incerteza_efetiva_uSv"]),
                f"σ rel = {rc['incerteza_relativa']*100:.2f}%",
            )
            k3.metric(
                "Dose Efetiva — Brinco + Colar",
                fmt_val_sd(ra["dose_efetiva_uSv"], ra["incerteza_efetiva_uSv"]),
                f"σ rel = {ra['incerteza_relativa']*100:.2f}%",
            )

            st.markdown("#### Dose Equivalente em cada Órgão ($H_T$, µSv)")
            df_org = montar_tabela_orgaos(rb, rc, ra)
            st.dataframe(
                df_org[
                    [
                        "Órgão / Tecido (ICRP 103)",
                        "wT",
                        "H_T Brinco (µSv ± σ)",
                        "H_T Colar (µSv ± σ)",
                        "H_T Brinco + Colar (µSv ± σ)",
                    ]
                ],
                use_container_width=True,
                hide_index=True,
            )

            with st.expander(f"Ver os 13 Tecidos Restantes (Remainder Tissues) — {nuc}"):
                df_rem = montar_tabela_remainder(rb, rc, ra)
                st.dataframe(
                    df_rem[
                        [
                            "Órgão Restante (Remainder)",
                            "H_T Brinco (µSv ± σ)",
                            "H_T Colar (µSv ± σ)",
                            "H_T Brinco + Colar (µSv ± σ)",
                        ]
                    ],
                    use_container_width=True,
                    hide_index=True,
                )

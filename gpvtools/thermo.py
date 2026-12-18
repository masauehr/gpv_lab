"""気温・湿度・気圧から相当温位などを計算する（Bolton 1980 の式。metpy と同じ形で、metpy 無しでも動く）。"""
from __future__ import annotations

import numpy as np

RD_OVER_G = 29.27          # 乾燥空気の気体定数/重力加速度 [m/K]（静力学の概算用）
KAPPA = 0.2854             # Bolton の乾燥断熱の指数


def saturation_vapor_pressure_hpa(t_c):
    """飽和水蒸気圧 [hPa]（Bolton 1980, 式10）。t_c は摂氏。"""
    return 6.112 * np.exp(17.67 * t_c / (t_c + 243.5))


def dewpoint_c(t_c, rh_pct):
    """気温[℃]と相対湿度[%]から露点[℃]。相対湿度は 1% 未満を 1% に切り上げて log の発散を避ける。"""
    e = np.clip(rh_pct, 1.0, 100.0) / 100.0 * saturation_vapor_pressure_hpa(t_c)
    ln = np.log(e / 6.112)
    return 243.5 * ln / (17.67 - ln)


def theta_e_k(p_hpa, t_k, rh_pct):
    """相当温位 [K]。

    p_hpa: 気圧[hPa]（地上気圧）、t_k: 気温[K]、rh_pct: 相対湿度[%]。
    手順: 露点 → 水蒸気圧 e → 混合比 r → 持ち上げ凝結高度の温度 T_L → 相当温位（Bolton の式39）。
    MSM 地上の 1.5 m 気温・相対湿度と地上気圧から作る想定（値は概算で、図で空間分布を見る用途）。
    """
    t_c = t_k - 273.15
    td_c = dewpoint_c(t_c, rh_pct)
    td = td_c + 273.15
    e = saturation_vapor_pressure_hpa(td_c)                 # 実際の水蒸気圧[hPa]
    r = 0.622 * e / (p_hpa - e)                            # 混合比[kg/kg]
    t_l = 56.0 + 1.0 / (1.0 / (td - 56.0) + np.log(t_k / td) / 800.0)
    th_l = t_k * (1000.0 / (p_hpa - e)) ** KAPPA * (t_k / t_l) ** (0.28 * r)
    return th_l * np.exp((3036.0 / t_l - 1.78) * r * (1.0 + 0.448 * r))


def terrain_height_est_m(t_k, pres_hpa, prmsl_hpa):
    """モデル地形高度の概算 [m]。海面更正気圧(PRMSL)と地上気圧(PRES)の比から静力学で求める。

    z ≈ (Rd/g)·T·ln(PRMSL/PRES)。海上では 0 付近、山地では高くなる。更正の仮定を含む概算で、
    絶対値の精度は求めない（陸と海・山と平地の違いが位置どおりに出るかを見る用途）。
    """
    return RD_OVER_G * t_k * np.log(prmsl_hpa / pres_hpa)


def rh_from_dewpoint(t_k, td_k):
    """気温 t_k[K]・露点 td_k[K] から相対湿度[%]（Bolton の飽和水蒸気圧の比。0〜100に収める）。"""
    rh = 100.0 * saturation_vapor_pressure_hpa(np.asarray(td_k) - 273.15) / saturation_vapor_pressure_hpa(np.asarray(t_k) - 273.15)
    return np.clip(rh, 0.0, 100.0)

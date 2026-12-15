"""Write complete component inventories and dimensionless experiment tables."""
import csv
from pathlib import Path
from itertools import product
import sympy as s

ROOT = Path(__file__).resolve().parents[1]
ASSETS = ROOT/"assets"
DATA = ASSETS/"data"
HEADERS = {
    "integrals": "kappa I_wall I_radial abs_E_over_Rv2 thin_abs_E_over_Rv2 relative_error_percent",
    "rays": "v_s kappa xi0_over_R t_over_R xi_over_R_DOP853 xi_over_R_RK45",
    "roots": "v_s kappa root_over_R_Brent root_over_R_exact linear_rate_times_R",
    "oblique": ("affine_over_R t x y z kt kx ky kz H_t H_x H_y H_z p_t p_x p_y p_z "
                "null_norm killing_charge max_position_error"),
    "tides": "y_over_R f R_df eigenvalue_1 eigenvalue_2 eigenvalue_3 trace Ricci_nn",
}


def write_csv(name, header, rows):
    with (DATA/(name+".csv")).open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(header.split())
        for row in rows:
            if len(row) != len(header.split()):
                raise ValueError(f"Unexpected number of columns in {name}")
            writer.writerow(row)


def entries(fields):
    for name, array in fields.items():
        indices = (product(*map(range, array.shape)) if isinstance(array, s.MatrixBase)
                   else sorted(array))
        for idx in indices:
            value = array[idx]
            yield name, "".join(map(str, idx)), s.sstr(value)


def export(h, audit, experiments):
    DATA.mkdir(parents=True, exist_ok=True)
    groups = {
        "metric": {"g_down": h.g, "g_up": h.inverse},
        "christoffel": {"Gamma_udd": h.connection},
        "riemann": {"R_uddd": h.mixed, "R_dddd": h.riemann, "R_frame": h.Rf},
        "ricci": {"Ricci_dd": h.ricci, "Ricci_frame": h.Ric},
        "einstein": {"G_dd": h.einstein, "G_frame": h.G,
                     "T_dd": h.einstein/(8*s.pi), "T_frame": h.stress},
        "weyl": {"C_dddd": h.weyl, "C_frame": h.Cf},
        "kinematics": {"nabla_n": h.grad_n, "K": h.K, "shear": h.shear,
                       "vorticity": h.rotation, "tidal": h.tides,
                       "lie_shift_K": h.lie_K, "normal_evolution_K": h.evolution,
                       "momentum_column": h.momentum, "stress_spatial": h.S},
    }
    for name, fields in groups.items():
        write_csv(name, "quantity indices expression", entries(fields))
    scalars = {**h.invariants, "expansion": h.theta, "K_trace": s.trace(h.K),
               "K_norm2": s.trace(h.K*h.K), "shear_norm2": s.trace(h.shear*h.shear),
               "energy": h.energy, "T_plus": h.null[0]/(8*s.pi), "T_minus": h.null[1]/(8*s.pi)}
    write_csv("scalars", "quantity expression", [(k, s.sstr(v)) for k, v in scalars.items()])
    for key, rows in experiments.items():
        write_csv(key, HEADERS[key], rows)
    write_csv("verification", "report test method scalar_entries max_abs_residual tolerance",
              sorted(audit.rows, key=lambda row: row[0]))


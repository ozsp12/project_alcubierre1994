"""Write complete component inventories and dimensionless experiment tables."""
import csv
from pathlib import Path
from itertools import product
from geometry import X, beta, shift, n
import sympy as s

ROOT = Path(__file__).resolve().parents[1]
# Relative to the repository or a temporary build directory.
DATA = Path("assets/data")
TEX = Path("assets/tex")
GUIDE = Path("guide")
FIGURE_DIR = GUIDE/"figures"
MANIFEST = Path("assets/manifest.json")
TEST_RESULTS = Path("assets/test_results.csv")
GENERATED_DIRS = (DATA, TEX, FIGURE_DIR)
HEADERS = {
    "trip": "time_years v_s distance_light_years",
    "integrals": "kappa I_wall I_radial abs_E_over_Rv2 thin_abs_E_over_Rv2 relative_error_percent",
    "rays": "v_s kappa xi0_over_R t_over_R xi_over_R_DOP853 xi_over_R_RK45",
    "roots": "v_s kappa root_over_R_Brent root_over_R_exact linear_rate_times_R",
    "oblique": ("affine_over_R t x y z kt kx ky kz H_t H_x H_y H_z p_t p_x p_y p_z "
                "null_norm killing_charge max_position_error"),
    "tides": "y_over_R f R_df eigenvalue_1 eigenvalue_2 eigenvalue_3 trace Ricci_nn",
}


def latex_value(value):
    """Compress repeated beta arguments, retaining every derivative index."""
    lookup = {beta: s.Symbol("beta")}
    for field in value.atoms(s.Function):
        if field.func == beta.func:
            lookup[field] = s.Symbol("beta")
    for derivative in value.atoms(s.Derivative):
        if derivative.expr.func == beta.func:
            suffix = "".join(map(str, sorted(derivative.variables, key=X.index)))
            lookup[derivative] = s.Symbol("beta_"+suffix)
    result = value.xreplace(lookup)
    return s.latex(result, mat_delim="(", mat_str="matrix")


def write_csv(folder, name, header, rows):
    with (folder/(name+".csv")).open("w", newline="", encoding="utf-8") as file:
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


def export(folder, h, audit, experiments, probes, results):
    folder.mkdir(parents=True, exist_ok=True)

    def save(name, header, rows):
        write_csv(folder, name, header, rows)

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
        save(name, "quantity indices expression", entries(fields))
    scalars = {**h.invariants, "expansion": h.theta, "K_trace": s.trace(h.K),
               "K_norm2": s.trace(h.K*h.K), "shear_norm2": s.trace(h.shear*h.shear),
               "energy": h.energy, "T_plus": h.null[0]/(8*s.pi), "T_minus": h.null[1]/(8*s.pi)}
    save("scalars", "quantity expression", [(k, s.sstr(v)) for k, v in scalars.items()])
    for key, rows in experiments.items():
        save(key, HEADERS[key], rows)
    save("verification", "report test method scalar_entries max_abs_residual tolerance status id",
         sorted(audit.rows, key=lambda row: row[0]))
    status = {row[7]: row[6] for row in audit.rows}
    save("residuals", "report test_id entry signed_residual tolerance status",
         ((*row, status[row[1]]) for row in sorted(audit.details)))
    save("probes", "report quantity indices t x y z beta symbolic stencil residual", probes)
    save("expressions", "report step quantity expression latex",
         ((number, step, name, s.sstr(value), latex_value(value))
          for number, rows in results.items()
          for step, (name, value) in enumerate(rows, 1)))
    save("frame", "quantity indices expression", entries({"shift": shift, "normal": n,
                                                          "coframe": h.coframe}))



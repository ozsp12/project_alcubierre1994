"""Write complete component inventories and dimensionless experiment tables."""
import csv
from pathlib import Path
from itertools import product
from geometry import X, beta
from results import tensor_sets
import sympy as s

ROOT = Path(__file__).resolve().parents[1]
# Relative to the repository or a temporary build directory.
ASSETS = Path("assets")
DATA = ASSETS/"data"
TEX = ASSETS/"tex"
PDF = ASSETS/"pdf"
FIGURE_DIR = ASSETS/"figures"
MANIFEST = ASSETS/"manifest.json"
TEST_RESULTS = ASSETS/"test_results.csv"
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


def entries(array):
    """Enumerate every tensor entry in the same order for CSV and LaTeX."""
    indices = (product(*map(range, array.shape)) if isinstance(array, s.MatrixBase)
               else sorted(array))
    for idx in indices:
        yield "".join(map(str, idx)), s.sympify(array[idx])


def export(folder, h, audit, experiments, probes, results):
    folder.mkdir(parents=True, exist_ok=True)

    def save(name, header, rows):
        write_csv(folder, name, header, rows)

    for name, fields in tensor_sets(h).items():
        save(name, "quantity indices expression latex",
             ((key, index, s.sstr(value), latex_value(value))
              for key, (_, array) in fields.items() for index, value in entries(array)))
    scalars = {**h.invariants, "expansion": h.theta, "K_trace": s.trace(h.K),
               "K_norm2": s.trace(h.K*h.K), "shear_norm2": s.trace(h.shear*h.shear),
               "energy": h.energy, "T_plus": h.null[0]/(8*s.pi), "T_minus": h.null[1]/(8*s.pi)}
    save("scalars", "quantity expression latex",
         ((k, s.sstr(v), latex_value(v)) for k, v in scalars.items()))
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

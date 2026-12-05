# /// script
# requires-python = ">=3.10, <3.13"
# dependencies = [
#     "pymol-open-source-whl",
# ]
# ///
"""Render Figure 4 structural panels (6 high-resolution PNGs + PyMOL .pse sessions).

Produces in results/reanalysis_2026/07_structure_fig4/pymol_renders/:
  1) fig4A_pf00144_pocket.png (.pse)
  2) fig4A_pf13354_pocket_kig.png (.pse)
  3) fig4C_1cef_sites_3d.png (.pse)
  4) fig4D_vf06_monomer.png (.pse)
  5) fig4D_vf24_monomer.png (.pse)
  6) fig4C_cbm_docking_overlay.png (.pse)  [main Fig 4C; needs panelC_docking_face/ first]

Run from repository root:
  uv run scripts/visualization/04_render_fig4_structures_2026.py [stem ...]
"""

from __future__ import annotations

import os
from pathlib import Path

os.environ["PYOPENGL_PLATFORM"] = "osmesa"

import pymol  # type: ignore

pymol.pymol_argv = ["pymol", "-cq"]
pymol.finish_launching()

from pymol import cmd  # type: ignore

REPO_ROOT = Path(__file__).resolve().parents[2]
PDB_DIR = REPO_ROOT / "data" / "structures" / "ProteinStructure"
EXTRACTED_DIR = REPO_ROOT / "results" / "reanalysis_2026" / "07_structure_fig4" / "af3_server_results" / "extracted"
OUT_DIR = REPO_ROOT / "results" / "reanalysis_2026" / "07_structure_fig4" / "pymol_renders"

STRUCT_1CEF = PDB_DIR / "1cef_STREPTOMYCES_PF00144.pdb"
STRUCT_1BUE = PDB_DIR / "1bue_ENTEROBACTER_PF13354.pdb"
STRUCT_VF06 = (
    EXTRACTED_DIR
    / "f4_pf00144_vf_06_2974703886_000001"
    / "fold_f4_pf00144_vf_06_2974703886_000001_model_0.cif"
)
STRUCT_VF24 = (
    EXTRACTED_DIR
    / "f4_pf13354_vf_24_3300040801_003590"
    / "fold_f4_pf13354_vf_24_3300040801_003590_model_0.cif"
)

# Verified from Fig4B_Site_Coordinates_2026.tsv + Architecture_ContrastFEL_Sites_2026.tsv
# (PF00144_VirionFusion_bact on 1cef_STREPTOMYCES_PF00144, q < 0.1, ser_codon_box_switch == False).
# Note: HMM col 54 (1cef Ser62) is excluded from higher_in_test due to serine codon-box switching.
PF00144_LOWER_IN_TEST_1CEF = [
    20, 24, 31, 35, 37, 40, 53, 55, 57, 59, 61, 71, 79, 80, 82, 96,
    117, 118, 145, 155, 157, 163, 177, 180, 185, 192, 194, 204, 205, 207,
    214, 215, 217, 226, 227, 237, 244, 248, 249, 293, 295, 299, 306, 308,
    312, 315, 316, 317, 323, 326, 327, 328,
]
PF00144_HIGHER_IN_TEST_1CEF = [
    42, 49, 74, 75, 91, 115, 126, 149, 210, 219,
    254, 257, 259, 265, 268, 270, 272, 280, 281,
]

# Verified from Fig4D_Interface_Residues_2026.tsv for F4_PF00144_VF_06_2974703886_000001
VF06_SBL_INTERFACE = [152, 153, 154, 155, 159, 163, 164, 166, 167, 251, 252, 253, 254, 255]
VF06_CBM_INTERFACE = [607, 608, 610, 613, 614, 617, 631]

WIDTH = 1600
# pocket callouts: ~30 px on a 1600 px render is about 6 pt once the image is printed ~55 mm wide
POCKET_LABEL_SIZE = 26
HEIGHT = 1200
DPI = 300


def register_palette() -> None:
    """Define exact repository hex colors in PyMOL."""
    palette = {
        "sbl_viral": (0x21, 0x66, 0xAC),       # #2166AC
        "ref_grey": (0x9E, 0x9E, 0x9E),        # #9E9E9E
        "ref_dark": (0x73, 0x73, 0x73),        # #737373 (sticks on crystal)
        "ref_light": (0xE0, 0xE0, 0xE0),       # #E0E0E0 (1cef fig4C)
        "partner_green": (0x4D, 0xAF, 0x4A),   # #4DAF4A
        "partner_tint": (0x74, 0xC4, 0x76),    # #74C476
        "cat_crimson": (0xB2, 0x18, 0x2B),     # #B2182B
        "mut_orange": (0xC2, 0x6A, 0x1B),      # #C26A1B
        "linker_grey": (0xBF, 0xBF, 0xBF),     # #BFBFBF
        "iface_blue": (0x6B, 0xAE, 0xD6),      # #6BAED6
        "conn_grey": (0x55, 0x55, 0x55),       # #555555
        "face_amber": (0xE6, 0xAB, 0x02),      # #E6AB02 (CBM docking face, fig4C overlay)
    }
    for name, rgb in palette.items():
        cmd.set_color(name, list(rgb))


def reset_scene() -> None:
    """Reinitialize PyMOL scene with publication-grade defaults and white background."""
    cmd.reinitialize()
    register_palette()
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("ray_shadows", 0)
    cmd.set("antialias", 2)
    cmd.set("orthoscopic", 1)
    cmd.set("depth_cue", 0)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_smooth_loops", 1)
    cmd.set("cartoon_oval_length", 1.15)
    cmd.set("cartoon_oval_width", 0.25)
    cmd.set("cartoon_tube_radius", 0.35)
    cmd.set("stick_radius", 0.20)
    cmd.set("sphere_quality", 3)
    cmd.set("ambient", 0.30)
    cmd.set("direct", 0.65)
    cmd.set("specular", 0.15)
    cmd.set("shininess", 12.0)
    cmd.set("label_font_id", 7)
    cmd.set("label_size", 13)
    cmd.set("label_color", "black")
    cmd.set("label_outline_color", "white")
    cmd.set("label_shadow_mode", 0)
    cmd.set("dash_gap", 0.35)
    cmd.set("dash_radius", 0.05)


def load_verified(path: Path, obj_name: str) -> None:
    """Load structure, verify non-empty atom count, and remove solvent/waters."""
    if not path.is_file():
        cmd.quit()
        raise FileNotFoundError(f"Missing structure file: {path}")
    cmd.load(str(path), obj_name)
    n_atoms = cmd.count_atoms(obj_name)
    if n_atoms == 0:
        print(f"ERROR: loaded 0 atoms from {path}")
        cmd.quit()
        raise RuntimeError(f"0 atoms in {path}")
    if cmd.count_atoms("name CA") == cmd.count_atoms("all"):
        cmd.set("cartoon_trace", 1)
    cmd.remove(f"{obj_name} and (solvent or hetatm)")
    print(f"Loaded {obj_name}: {cmd.count_atoms(obj_name)} protein atoms from {path.name}", flush=True)


def save_outputs(stem: str, ray: int = 1) -> None:
    """Save both PNG (1600x1200) and PSE session file."""
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    png_path = OUT_DIR / f"{stem}.png"
    pse_path = OUT_DIR / f"{stem}.pse"
    cmd.png(str(png_path), width=WIDTH, height=HEIGHT, dpi=DPI, ray=ray)
    cmd.save(str(pse_path))
    print(f"Saved {png_path.relative_to(REPO_ROOT)} and {pse_path.relative_to(REPO_ROOT)}", flush=True)


def color_sticks_by_carbon(selection: str, carbon_color: str) -> None:
    """Color carbon atoms of sticks with palette hue while keeping O/N/S element colors."""
    cmd.color(carbon_color, f"({selection}) and elem C")
    cmd.color("red", f"({selection}) and elem O")
    cmd.color("blue", f"({selection}) and elem N")
    cmd.color("yellow", f"({selection}) and elem S")


def place_label(
    obj_name: str,
    selection: str,
    text: str,
    offset: list[float],
    size: int = 13,
    color: str = "black",
) -> None:
    """Attach a crisp label via an independent pseudoatom object with camera-space offset."""
    cmd.pseudoatom(obj_name, selection=selection, label=text)
    cmd.hide("everything", obj_name)
    cmd.show("labels", obj_name)
    cmd.set("label_size", size, obj_name)
    cmd.set("label_color", color, obj_name)
    cmd.set("label_position", offset, obj_name)


def place_callout(
    obj_name: str,
    selection: str,
    text: str,
    cam_offset: list[float],
    size: int = 15,
    color: str = "cat_crimson",
    line_color: str | None = None,
) -> None:
    """Place a label in 3D open space with a thin dashed pointer back to the target atom."""
    atoms = cmd.get_model(selection).atom
    if not atoms:
        return
    ax, ay, az = atoms[0].coord
    v = cmd.get_view()
    # In PyMOL get_view(), rows 0..2 of v[0:9] transform model->camera, so columns transform camera->model
    dx, dy, dz = cam_offset
    px = ax + v[0] * dx + v[1] * dy + v[2] * dz
    py = ay + v[3] * dx + v[4] * dy + v[5] * dz
    pz = az + v[6] * dx + v[7] * dy + v[8] * dz
    cmd.pseudoatom(obj_name, pos=[px, py, pz], label=text)
    cmd.hide("everything", obj_name)
    cmd.show("labels", obj_name)
    cmd.set("label_size", size, obj_name)
    cmd.set("label_color", color, obj_name)
    # Offset text slightly past the pointer endpoint along its direction so text never covers the line tip
    lx = -1.2 if dx < -1.5 else (1.2 if dx > 1.5 else 0.0)
    ly = -1.2 if dy < -1.0 else (1.2 if dy > 1.0 else 0.0)
    cmd.set("label_position", [lx, ly, 2.0], obj_name)
    dname = f"ptr_{obj_name}"
    cmd.distance(dname, selection, obj_name)
    cmd.hide("labels", dname)
    cmd.set("dash_color", line_color or color, dname)
    cmd.set("dash_gap", 0.25, dname)
    cmd.set("dash_radius", 0.04, dname)


def render_fig4a_pf00144_pocket() -> None:
    """1) VF_06 SBL domain superposed onto 1cef, zoomed on active-site pocket."""
    reset_scene()
    load_verified(STRUCT_1CEF, "ref_1cef")
    load_verified(STRUCT_VF06, "vf06")

    cmd.hide("everything", "all")
    cmd.select("vf06_sbl", "vf06 and resi 83-422")
    res = cmd.super("vf06_sbl", "ref_1cef and chain A")
    print(f"[fig4A_pf00144_pocket] super RMSD = {res[0]:.3f} A over {res[1]} atoms", flush=True)

    cmd.show("cartoon", "ref_1cef and chain A")
    cmd.show("cartoon", "vf06_sbl")
    cmd.color("ref_grey", "ref_1cef")
    cmd.color("sbl_viral", "vf06_sbl")
    cmd.set("cartoon_transparency", 0.74, "ref_1cef")
    cmd.set("cartoon_transparency", 0.62, "vf06_sbl")

    # 1cef: S62-V63-T64-K65, Y159-S160-N161, H298-T299-G300
    # VF_06: S136-H137-T138-K139, Y237-V238-N239, H379-P380-G381
    cmd.select("ref_pocket", "ref_1cef and chain A and resi 62+65+159+161+298+299+300")
    cmd.select("vir_pocket", "vf06 and resi 136+139+237+239+379+380+381")
    cmd.show("sticks", "(ref_pocket or vir_pocket) and not hydro")
    cmd.show("sticks", "(ref_1cef and resi 299-300 and name N+CA+C+O) or (vf06 and resi 380-381 and name N+CA+C+O)")

    color_sticks_by_carbon("ref_pocket", "ref_dark")
    color_sticks_by_carbon("vir_pocket", "sbl_viral")
    color_sticks_by_carbon("ref_1cef and chain A and resi 62", "cat_crimson")
    color_sticks_by_carbon("vf06 and resi 136", "cat_crimson")

    d_sk = cmd.get_distance("vf06 and resi 136 and name OG", "vf06 and resi 139 and name NZ")
    d_sy = cmd.get_distance("vf06 and resi 136 and name OG", "vf06 and resi 237 and name OH")
    # oxyanion hole = backbone N of Ser136 and of the residue after the motif-3 Gly (S382; T301 in 1cef)
    d_so = cmd.get_distance("vf06 and resi 136 and name OG", "vf06 and resi 382 and name N")
    d_nn = cmd.get_distance("vf06 and resi 136 and name N", "vf06 and resi 382 and name N")
    print(f"[fig4A_pf00144_pocket] VF_06 Ser136 OG -> Lys139 NZ: {d_sk:.2f} A, Tyr237 OH: {d_sy:.2f} A, "
          f"Ser382 N: {d_so:.2f} A; oxyanion hole Ser136 N - Ser382 N: {d_nn:.2f} A", flush=True)

    cmd.set("dash_color", "cat_crimson")
    for dname, a1, a2 in [
        ("d_sk", "vf06 and resi 136 and name OG", "vf06 and resi 139 and name NZ"),
        ("d_sy", "vf06 and resi 136 and name OG", "vf06 and resi 237 and name OH"),
    ]:
        cmd.distance(dname, a1, a2)
        cmd.hide("labels", dname)

    cmd.orient("vir_pocket")
    cmd.turn("y", -25)
    cmd.turn("x", 15)
    cmd.zoom("vir_pocket | ref_pocket", buffer=6.2, complete=1)

    place_callout("lbl_k139", "vf06 and resi 139 and name NZ", "K139 / K65", [2.0, 3.2, 4.0], size=POCKET_LABEL_SIZE, color="black", line_color="conn_grey")
    place_callout("lbl_s136", "vf06 and resi 136 and name OG", "S136 / S62", [4.2, 2.2, 4.0], size=POCKET_LABEL_SIZE, color="cat_crimson")
    place_callout("lbl_n239", "vf06 and resi 239 and name ND2", "N239 / N161", [-4.6, 2.8, 4.0], size=POCKET_LABEL_SIZE, color="black", line_color="conn_grey")
    place_callout("lbl_y237", "vf06 and resi 237 and name CZ", "Y237 / Y159", [-5.4, -1.6, 4.0], size=POCKET_LABEL_SIZE, color="black", line_color="conn_grey")
    place_callout("lbl_h379", "vf06 and resi 379 and name NE2", "H379 / H298", [-0.4, -4.6, 4.0], size=POCKET_LABEL_SIZE, color="black", line_color="conn_grey")
    place_callout("lbl_p380", "vf06 and resi 380 and name CG", "P380 / T299", [3.6, -3.2, 4.0], size=POCKET_LABEL_SIZE, color="black", line_color="conn_grey")
    place_callout("lbl_g381", "vf06 and resi 381 and name CA", "G381 / G300", [5.2, -0.3, 4.0], size=POCKET_LABEL_SIZE, color="black", line_color="conn_grey")
    cmd.zoom("vir_pocket | ref_pocket | lbl_*", buffer=8.5, complete=1)
    cmd.clip("slab", 32)

    save_outputs("fig4A_pf00144_pocket", ray=1)


def render_fig4a_pf13354_pocket_kig() -> None:
    """2) VF_24 SBL domain superposed onto 1bue (KTG), zoomed on active site + KIG."""
    reset_scene()
    load_verified(STRUCT_1BUE, "ref_1bue")
    load_verified(STRUCT_VF24, "vf24")

    cmd.hide("everything", "all")
    cmd.select("vf24_sbl", "vf24 and resi 101-338")
    ce = cmd.cealign("ref_1bue and chain A", "vf24_sbl")
    pocket_pairs = [(70, 142), (73, 145), (130, 195), (233, 286), (234, 287), (235, 288), (236, 289)]
    pair_args: list[str] = []
    for r_res, v_res in pocket_pairs:
        pair_args.extend([f"vf24 and resi {v_res} and name CA", f"ref_1bue and chain A and resi {r_res} and name CA"])
    pocket_rmsd = cmd.pair_fit(*pair_args)
    print(
        f"[fig4A_pf13354_pocket_kig] cealign RMSD = {ce['RMSD']:.2f} A ({ce['alignment_length']} res); "
        f"pocket CA pair_fit RMSD = {pocket_rmsd:.3f} A (7 pairs)",
        flush=True,
    )

    cmd.show("cartoon", "ref_1bue and chain A")
    cmd.show("cartoon", "vf24_sbl")
    cmd.color("ref_grey", "ref_1bue")
    cmd.color("sbl_viral", "vf24_sbl")
    cmd.set("cartoon_transparency", 0.74, "ref_1bue")
    cmd.set("cartoon_transparency", 0.64, "vf24_sbl")

    # 1bue: S70, K73, S130, D233, K234, T235, G236
    # VF_24: S142, K145, S195, G286, K287, I288, G289
    cmd.select("ref_pocket", "ref_1bue and chain A and resi 70+73+130+233+234+235+236")
    cmd.select("vir_pocket", "vf24 and resi 142+145+195+286+287+288+289")
    cmd.show("sticks", "(ref_pocket or vir_pocket) and not hydro")
    cmd.show("sticks", "(ref_1bue and resi 233-236 and name N+CA+C+O) or (vf24 and resi 286-289 and name N+CA+C+O)")

    color_sticks_by_carbon("ref_pocket", "ref_dark")
    color_sticks_by_carbon("vir_pocket", "sbl_viral")
    color_sticks_by_carbon("ref_1bue and chain A and resi 70", "cat_crimson")
    color_sticks_by_carbon("vf24 and resi 142", "cat_crimson")
    color_sticks_by_carbon("vf24 and resi 288", "mut_orange")
    cmd.show("spheres", "vf24 and resi 286 and name CA")
    cmd.set("sphere_scale", 0.36, "vf24 and resi 286 and name CA")
    cmd.color("mut_orange", "vf24 and resi 286 and name CA")

    d_sk = cmd.get_distance("vf24 and resi 142 and name OG", "vf24 and resi 145 and name NZ")
    d_ss = cmd.get_distance("vf24 and resi 142 and name OG", "vf24 and resi 195 and name OG")
    # oxyanion hole = backbone N of S142 and of the residue after the motif-3 Gly (N290; Ambler 237 in 1bue)
    d_so = cmd.get_distance("vf24 and resi 142 and name OG", "vf24 and resi 290 and name N")
    d_nn = cmd.get_distance("vf24 and resi 142 and name N", "vf24 and resi 290 and name N")
    print(f"[fig4A_pf13354_pocket_kig] VF_24 S142 OG -> K145 NZ: {d_sk:.2f} A, S195 OG: {d_ss:.2f} A, "
          f"N290 N: {d_so:.2f} A; oxyanion hole S142 N - N290 N: {d_nn:.2f} A", flush=True)

    cmd.set("dash_color", "cat_crimson")
    for dname, a1, a2 in [
        ("d_sk", "vf24 and resi 142 and name OG", "vf24 and resi 145 and name NZ"),
        ("d_ss", "vf24 and resi 142 and name OG", "vf24 and resi 195 and name OG"),
    ]:
        cmd.distance(dname, a1, a2)
        cmd.hide("labels", dname)

    cmd.orient("vir_pocket")
    cmd.turn("y", 25)
    cmd.turn("x", -10)
    cmd.zoom("vir_pocket | ref_pocket", buffer=6.2, complete=1)

    place_callout("lbl_i288", "vf24 and resi 288 and name CD1", "I288 / T235", [-3.8, 3.6, 4.0], size=POCKET_LABEL_SIZE, color="mut_orange")
    place_callout("lbl_g289", "vf24 and resi 289 and name CA", "G289 / G236", [-5.8, 0.8, 4.0], size=POCKET_LABEL_SIZE, color="black", line_color="conn_grey")
    place_callout("lbl_g286", "ref_1bue and chain A and resi 233 and name CG", "G286 / D233", [-5.2, -2.2, 4.0], size=POCKET_LABEL_SIZE, color="black", line_color="conn_grey")
    place_callout("lbl_k287", "vf24 and resi 287 and name CG", "K287 / K234", [-0.5, -4.6, 4.0], size=POCKET_LABEL_SIZE, color="black", line_color="conn_grey")
    place_callout("lbl_s142", "vf24 and resi 142 and name OG", "S142 / S70", [2.8, 3.4, 4.0], size=POCKET_LABEL_SIZE, color="cat_crimson")
    place_callout("lbl_s195", "vf24 and resi 195 and name OG", "S195 / S130", [5.2, 0.5, 4.0], size=POCKET_LABEL_SIZE, color="black", line_color="conn_grey")
    place_callout("lbl_k145", "vf24 and resi 145 and name NZ", "K145 / K73", [4.4, -3.0, 4.0], size=POCKET_LABEL_SIZE, color="black", line_color="conn_grey")
    cmd.zoom("vir_pocket | ref_pocket | lbl_*", buffer=8.5, complete=1)
    cmd.clip("slab", 32)

    save_outputs("fig4A_pf13354_pocket_kig", ray=1)


def render_fig4c_1cef_sites_3d() -> None:
    """3) 1cef cartoon (#E0E0E0) with CA spheres for PF00144_VirionFusion_bact clean sites."""
    reset_scene()
    load_verified(STRUCT_1CEF, "ref_1cef")

    cmd.hide("everything", "all")
    cmd.show("cartoon", "ref_1cef and chain A")
    cmd.color("ref_light", "ref_1cef")
    cmd.set("cartoon_transparency", 0.15, "ref_1cef")

    cmd.create("sites_ca", "ref_1cef and chain A and name CA")
    cmd.hide("everything", "sites_ca")

    lower_sel = "sites_ca and resi " + "+".join(str(r) for r in PF00144_LOWER_IN_TEST_1CEF)
    higher_sel = "sites_ca and resi " + "+".join(str(r) for r in PF00144_HIGHER_IN_TEST_1CEF)
    ser_ca_sel = "sites_ca and resi 62"
    ser_stick_sel = "ref_1cef and chain A and resi 62"

    print(
        f"[fig4C_1cef_sites_3d] lower_in_test CAs={cmd.count_atoms(lower_sel)}, "
        f"higher_in_test CAs={cmd.count_atoms(higher_sel)}, Ser62 CA={cmd.count_atoms(ser_ca_sel)}",
        flush=True,
    )

    cmd.show("spheres", lower_sel)
    cmd.color("sbl_viral", lower_sel)
    cmd.set("sphere_scale", 0.85, lower_sel)

    cmd.show("spheres", higher_sel)
    cmd.color("mut_orange", higher_sel)
    cmd.set("sphere_scale", 0.95, higher_sel)

    cmd.show("sticks", f"{ser_stick_sel} and not hydro")
    cmd.color("cat_crimson", ser_stick_sel)
    cmd.show("spheres", ser_ca_sel)
    cmd.color("cat_crimson", ser_ca_sel)
    cmd.set("sphere_scale", 1.15, ser_ca_sel)

    cmd.orient("ref_1cef and chain A")
    cmd.turn("y", 25)
    cmd.turn("x", 10)
    place_callout("lbl_ser62", ser_ca_sel, "Ser62", [0.0, -27.0, 12.0], size=15, color="cat_crimson")
    cmd.zoom("ref_1cef and chain A | lbl_ser62", buffer=2.2, complete=1)

    save_outputs("fig4C_1cef_sites_3d", ray=1)


def render_fig4d_vf06_monomer() -> None:
    """4) VF_06 full-length monomer showing distal back-side CBM docking vs unoccluded Ser136."""
    reset_scene()
    load_verified(STRUCT_VF06, "vf06")

    cmd.hide("everything", "all")
    cmd.show("cartoon", "vf06")
    cmd.color("linker_grey", "vf06")
    cmd.color("sbl_viral", "vf06 and resi 83-422")
    cmd.color("partner_green", "vf06 and resi 463-656")

    sbl_if_sel = "vf06 and resi " + "+".join(str(r) for r in VF06_SBL_INTERFACE)
    cbm_if_sel = "vf06 and resi " + "+".join(str(r) for r in VF06_CBM_INTERFACE)
    ser_sel = "vf06 and resi 136"

    cmd.show("sticks", f"({sbl_if_sel}) and not hydro")
    color_sticks_by_carbon(sbl_if_sel, "iface_blue")
    cmd.show("sticks", f"({cbm_if_sel}) and not hydro")
    color_sticks_by_carbon(cbm_if_sel, "partner_tint")

    cmd.show("sticks", f"{ser_sel} and not hydro")
    cmd.show("spheres", f"{ser_sel} and name CA+OG")
    cmd.color("cat_crimson", ser_sel)
    cmd.set("sphere_scale", 0.80, f"{ser_sel} and name CA+OG")

    d_ser_cbm = cmd.get_distance(f"{ser_sel} and name OG", "vf06 and resi 613 and name CA")
    print(f"[fig4D_vf06_monomer] Ser136 OG -> CBM Leu613 CA: {d_ser_cbm:.2f} A", flush=True)

    # Front-facing open Ser136 cleft on SBL (left, blue) with CBM (right, green) docked on back side
    cmd.orient("vf06")
    cmd.turn("x", 30)
    cmd.turn("y", 195)
    cmd.turn("z", -10)
    place_callout("lbl_ser136", "vf06 and resi 136 and name OG", "Ser136", [-6.0, -26.0, 12.0], size=15, color="cat_crimson")
    cmd.zoom("vf06 | lbl_ser136", buffer=2.8, complete=1)

    save_outputs("fig4D_vf06_monomer", ray=1)


def _clayout_models() -> list[dict]:
    """Face-docked C-layout models (Fig4C_Docking_Face_Models_2026.tsv) with SBL/CBM ranges from the AF3 manifest."""
    import csv

    s4 = REPO_ROOT / "results" / "reanalysis_2026" / "07_structure_fig4"
    with open(s4 / "panelC_docking_face" / "Fig4C_Docking_Face_Models_2026.tsv", encoding="utf-8") as fh:
        models = [r for r in csv.DictReader(fh, delimiter="\t") if r["face_docked"] == "True"]
    with open(s4 / "af3_server_inputs" / "AF3_Server_Job_Manifest_2026.tsv", encoding="utf-8") as fh:
        manifest = {r["job_name"]: r for r in csv.DictReader(fh, delimiter="\t")}
    out = []
    for m in models:
        man = manifest[m["job_name"]]
        cbm = [d for d in man["domains_in_window"].split(";") if d.startswith("Phage_tail_CBM(")]
        c0, c1 = cbm[0][cbm[0].index("(") + 1:-1].split("-")
        folder = EXTRACTED_DIR / m["job_name"].lower()
        out.append({
            "model": m["model"],
            "cif": folder / f"fold_{m['job_name'].lower()}_model_0.cif",
            "sbl": (int(man["sbl_start_in_window"]), int(man["sbl_end_in_window"])),
            "cbm": (int(c0), int(c1)),
            "face_res": [int(x) for x in m["interface_resnums"].split(";") if x],
        })
    return out


def render_fig4c_cbm_docking_overlay() -> None:
    """6) The 8 face-docked C-layout models superposed on the VF_06 SBL: CBMs share one face, far from Ser136."""
    reset_scene()
    models = _clayout_models()
    ref = next(m for m in models if m["model"] == "VF_06")
    load_verified(ref["cif"], "vf06")
    s0, s1 = ref["sbl"]
    cmd.hide("everything", "all")
    cmd.show("cartoon", f"vf06 and resi {s0}-{s1}")
    cmd.color("sbl_viral", "vf06")
    cmd.set("cartoon_transparency", 0.25, "vf06")
    face_sel = "vf06 and resi " + "+".join(str(r) for r in ref["face_res"])
    cmd.color("face_amber", face_sel)
    cmd.show("sticks", f"({face_sel}) and not hydro and not name N+C+O")
    color_sticks_by_carbon(face_sel, "face_amber")
    visible = [f"(vf06 and resi {s0}-{s1})"]

    for m in models:
        obj = m["model"].lower().replace("_", "")
        if m["model"] != "VF_06":
            load_verified(m["cif"], obj)
            a0, a1 = m["sbl"]
            rms = cmd.super(f"{obj} and resi {a0}-{a1} and name CA", f"vf06 and resi {s0}-{s1} and name CA")
            print(f"[fig4C_cbm_overlay] {m['model']} SBL onto VF_06: RMSD {rms[0]:.2f} A over {rms[1]} CA", flush=True)
            cmd.hide("everything", obj)
        c0, c1 = m["cbm"]
        visible.append(f"({obj} and resi {c0}-{c1})")
        cmd.show("cartoon", f"{obj} and resi {c0}-{c1}")
        cmd.color("partner_green" if m["model"] == "VF_06" else "partner_tint", f"{obj} and resi {c0}-{c1}")
        if m["model"] != "VF_06":
            cmd.set("cartoon_transparency", 0.45, obj)

    ser_sel = "vf06 and resi 136"
    cmd.show("spheres", f"{ser_sel} and not hydro")
    cmd.color("cat_crimson", ser_sel)
    cmd.set("sphere_scale", 0.9, ser_sel)

    cmd.orient("vf06")
    cmd.turn("x", 30)
    cmd.turn("y", 195)
    cmd.turn("z", -10)
    place_callout("lbl_ser136c", "vf06 and resi 136 and name OG", "Ser136", [-6.0, -26.0, 12.0], size=18, color="cat_crimson")
    cmd.zoom(" or ".join(visible) + " or lbl_ser136c", buffer=1.5, complete=1)
    save_outputs("fig4C_cbm_docking_overlay", ray=1)


def render_fig4d_vf24_monomer() -> None:
    """5) VF_24 TMP window showing separated SBL & Endolysin domains and unoccluded Ser142."""
    reset_scene()
    load_verified(STRUCT_VF24, "vf24")

    cmd.hide("everything", "all")
    cmd.show("cartoon", "vf24")
    cmd.color("linker_grey", "vf24")
    cmd.color("sbl_viral", "vf24 and resi 101-338")
    cmd.color("partner_green", "vf24 and resi 384-544")

    ser_sel = "vf24 and resi 142"
    cmd.show("sticks", f"{ser_sel} and not hydro")
    cmd.show("spheres", f"{ser_sel} and name CA+OG")
    cmd.color("cat_crimson", ser_sel)
    cmd.set("sphere_scale", 0.80, f"{ser_sel} and name CA+OG")

    cmd.orient("vf24")
    cmd.turn("x", 20)
    cmd.turn("y", 150)
    cmd.turn("z", 28)
    place_callout("lbl_ser142", "vf24 and resi 142 and name OG", "Ser142", [-14.0, -14.0, 12.0], size=15, color="cat_crimson")
    cmd.zoom("vf24 | lbl_ser142", buffer=2.8, complete=1)

    save_outputs("fig4D_vf24_monomer", ray=1)


RENDERS = {
    "fig4A_pf00144_pocket": render_fig4a_pf00144_pocket,
    "fig4A_pf13354_pocket_kig": render_fig4a_pf13354_pocket_kig,
    "fig4C_1cef_sites_3d": render_fig4c_1cef_sites_3d,
    "fig4D_vf06_monomer": render_fig4d_vf06_monomer,
    "fig4D_vf24_monomer": render_fig4d_vf24_monomer,
    "fig4C_cbm_docking_overlay": render_fig4c_cbm_docking_overlay,
}


def main() -> None:
    """Render all panels, or only the stems given on the command line."""
    import sys

    wanted = sys.argv[1:] or list(RENDERS)
    try:
        for stem in wanted:
            RENDERS[stem]()
    finally:
        cmd.quit()


if __name__ == "__main__":
    main()

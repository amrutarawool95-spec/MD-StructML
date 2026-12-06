from __future__ import annotations
import os, tempfile
from pathlib import Path
from typing import Any
import mdtraj as md
import numpy as np
from fastapi import FastAPI, File, Form, HTTPException, UploadFile
from fastapi.middleware.cors import CORSMiddleware
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.metrics import silhouette_score

app = FastAPI(title="MD-StructML Analysis API", version="1.0.0")
allowed = os.getenv("CORS_ORIGINS", "*").split(",")
app.add_middleware(CORSMiddleware, allow_origins=allowed, allow_credentials=False,
                   allow_methods=["*"], allow_headers=["*"])

@app.get("/")
def health():
    return {"service": "MD-StructML", "status": "ready", "docs": "/docs"}

def safe_float(value: Any) -> float:
    return float(value) if np.isfinite(value) else 0.0

def analyze(topology_path: str, trajectory_path: str, stride: int) -> dict:
    traj = md.load(trajectory_path, top=topology_path, stride=stride)
    if traj.n_frames < 3:
        raise ValueError("At least three trajectory frames are required.")
    protein = traj.topology.select("protein and name CA")
    if len(protein) < 3:
        raise ValueError("Could not identify at least three protein alpha-carbon atoms.")
    # Align to the first analyzed frame before calculating positional metrics.
    traj.superpose(traj, 0, atom_indices=protein, ref_atom_indices=protein)
    time_ns = traj.time.astype(float) / 1000.0 if traj.time is not None else np.arange(traj.n_frames, dtype=float)
    rmsd = md.rmsd(traj, traj, 0, atom_indices=protein)
    rmsf_values = md.rmsf(traj, traj, 0, atom_indices=protein)
    rg = md.compute_rg(traj)
    sasa = md.shrake_rupley(traj, mode="atom")
    sasa_per_frame = sasa.sum(axis=1)
    # Hydrogen bonds use MDTraj's geometric donor/acceptor definition.
    hbonds = md.wernet_nilsson(traj)
    hbond_counts = np.array([len(x) for x in hbonds], dtype=float)

    # PCA over aligned CA Cartesian coordinates; this is exploratory essential dynamics.
    xyz = traj.xyz[:, protein, :].reshape(traj.n_frames, -1)
    pca = PCA(n_components=2)
    coords = pca.fit_transform(xyz)
    n_clusters = min(3, max(2, traj.n_frames // 10))
    n_clusters = min(n_clusters, traj.n_frames - 1)
    labels = KMeans(n_clusters=n_clusters, random_state=42, n_init=10).fit_predict(coords)
    sil = None
    if len(set(labels)) > 1 and len(set(labels)) < len(labels):
        try: sil = safe_float(silhouette_score(coords, labels))
        except Exception: sil = None

    # Map CA RMSF back to residue indices in the selected CA atom list.
    residues = [traj.topology.atom(int(i)).residue for i in protein]
    rmsf = [{"residue": int(r.index + 1), "rmsf_A": safe_float(v * 10.0)}
            for r, v in zip(residues, rmsf_values)]
    metrics = [{"time_ns": safe_float(t), "rmsd_A": safe_float(d * 10.0),
                "rg_nm": safe_float(g), "sasa_nm2": safe_float(s),
                "hbonds": safe_float(h)}
               for t, d, g, s, h in zip(time_ns, rmsd, rg, sasa_per_frame, hbond_counts)]
    mean_rmsd = safe_float(np.mean(rmsd) * 10.0)
    mean_rg = safe_float(np.mean(rg))
    mean_sasa = safe_float(np.mean(sasa_per_frame))
    mean_hb = safe_float(np.mean(hbond_counts))
    notes = [
        "RMSD is measured after C-alpha alignment to the first analyzed frame. A low or plateauing RMSD alone does not prove equilibration or biological stability.",
        "RMSF reports positional fluctuation of selected C-alpha atoms after alignment; interpret peaks using sequence, secondary structure and domain context.",
        "PCA and K-means are exploratory summaries of sampled coordinates. Cluster labels are not biological state annotations; test robustness across replicas and parameter choices."
    ]
    return {"source": "Computed from uploaded trajectory", "n_frames": int(traj.n_frames),
            "metrics": metrics, "rmsf": rmsf,
            "pca": [{"pc1": safe_float(x), "pc2": safe_float(y), "cluster": int(c)}
                    for (x, y), c in zip(coords, labels)],
            "summary": {"mean_rmsd_A": mean_rmsd, "mean_rg_nm": mean_rg,
                        "mean_sasa_nm2": mean_sasa, "mean_hbonds": mean_hb,
                        "silhouette": sil},
            "interpretation": notes,
            "metadata": {"stride": stride, "pca_explained_variance_ratio": pca.explained_variance_ratio_.tolist(),
                         "atom_selection": "protein and name CA", "units": {"distance": "angstrom", "sasa": "nm^2"}}}

@app.post("/analyze")
async def analyze_endpoint(topology: UploadFile = File(...), trajectory: UploadFile = File(...),
                           stride: int = Form(10)):
    if stride < 1 or stride > 1000:
        raise HTTPException(status_code=400, detail="stride must be between 1 and 1000")
    top_suffix = Path(topology.filename or "topology.pdb").suffix.lower()
    traj_suffix = Path(trajectory.filename or "trajectory.xtc").suffix.lower()
    if top_suffix not in {".pdb", ".gro"}:
        raise HTTPException(status_code=400, detail="Topology must be PDB or GRO.")
    if traj_suffix not in {".xtc", ".trr", ".dcd"}:
        raise HTTPException(status_code=400, detail="Trajectory must be XTC, TRR or DCD.")
    # Basic upload cap to reduce accidental memory exhaustion. Production deployments
    # should use object storage, job queues, authentication and per-user quotas.
    max_bytes = int(os.getenv("MAX_UPLOAD_MB", "500")) * 1024 * 1024
    with tempfile.TemporaryDirectory() as tmp:
        top_path, traj_path = Path(tmp) / f"top{top_suffix}", Path(tmp) / f"traj{traj_suffix}"
        for upload, dest in [(topology, top_path), (trajectory, traj_path)]:
            size = 0
            with dest.open("wb") as out:
                while chunk := await upload.read(1024 * 1024):
                    size += len(chunk)
                    if size > max_bytes:
                        raise HTTPException(status_code=413, detail="File exceeds configured upload limit.")
                    out.write(chunk)
        try:
            return analyze(str(top_path), str(traj_path), stride)
        except HTTPException:
            raise
        except Exception as exc:
            raise HTTPException(status_code=422, detail=f"Trajectory analysis failed: {exc}") from exc

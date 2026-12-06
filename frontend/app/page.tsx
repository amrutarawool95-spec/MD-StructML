"use client";

import {
  LineChart,
  Line,
  XAxis,
  YAxis,
  Tooltip,
  CartesianGrid,
  ResponsiveContainer,
  AreaChart,
  Area,
  ScatterChart,
  Scatter,
  ZAxis,
  Legend
} from "recharts";

import {
  Activity, Atom, BrainCircuit,
  Layers, Upload, FlaskConical
} from "lucide-react";

type Result = {
  source: string;
  n_frames: number;
  metrics: {
    time_ns: number;
    rmsd_A: number;
    rg_nm: number;
    sasa_nm2: number;
    hbonds: number;
  }[];
  rmsf: {
    residue: number;
    rmsf_A: number;
  }[];
  pca: {
    pc1: number;
    pc2: number;
    cluster: number;
  }[];
  summary: {
    mean_rmsd_A: number;
    mean_rg_nm: number;
    mean_sasa_nm2: number;
    mean_hbonds: number;
    silhouette: number | null;
  };
  interpretation: string[];
};

const demo: Result = {
  source: "Synthetic demonstration data",
  n_frames: 60,
  metrics: Array.from({ length: 60 }, (_, i) => ({
    time_ns: i * 0.5,
    rmsd_A: 1.8 + Math.sin(i / 7) * 0.22 + i / 500,
    rg_nm: 2.31 + Math.sin(i / 9) * 0.035,
    sasa_nm2: 112 + Math.cos(i / 8) * 5,
    hbonds: 8 + Math.round(Math.sin(i / 6) * 2)
  })),
  rmsf: Array.from({ length: 80 }, (_, i) => ({
    residue: i + 1,
    rmsf_A: 0.45 + Math.abs(Math.sin(i / 8)) * 0.25
  })),
  pca: Array.from({ length: 60 }, (_, i) => ({
    pc1: Math.sin(i / 13) * 2,
    pc2: Math.cos(i / 12) * 1.5,
    cluster: i < 20 ? 0 : i < 40 ? 1 : 2
  })),
  summary: {
    mean_rmsd_A: 1.94,
    mean_rg_nm: 2.31,
    mean_sasa_nm2: 112.4,
    mean_hbonds: 8.1,
    silhouette: 0.42
  },
  interpretation: [
    "RMSD fluctuations should be examined for equilibration and convergence.",
    "RMSF identifies residues with greater positional flexibility.",
    "PCA identifies dominant directions of conformational variation.",
    "Clustering is exploratory and requires independent validation."
  ]
};

export default function Home() {
  const [data, setData] = useState<Result>(demo);
  const [topology, setTopology] = useState<File | null>(null);
  const [trajectory, setTrajectory] = useState<File | null>(null);
  const [stride, setStride] = useState(10);
  const [api, setApi] = useState(
    process.env.NEXT_PUBLIC_API_BASE_URL || ""
  );
  const [status, setStatus] = useState("Demo data loaded");
  const [loading, setLoading] = useState(false);
  const [tab, setTab] = useState("overview");

  async function analyze() {
    if (!topology || !trajectory) {
      setStatus("Upload both topology and trajectory files.");
      return;
    }

    if (!api) {
      setStatus("Configure the external Python API URL.");
      return;
    }

    setLoading(true);
    setStatus("Analyzing trajectory...");

    try {
      const form = new FormData();
      form.append("topology", topology);
      form.append("trajectory", trajectory);
      form.append("stride", String(stride));

      const response = await fetch(
        `${api.replace(/\/$/, "")}/analyze`,
        { method: "POST", body: form }
      );

      if (!response.ok) {
        throw new Error(await response.text());
      }

      const result = await response.json();
      setData(result);
      setStatus("Analysis completed successfully.");
    } catch (error) {
      setStatus(
        error instanceof Error ? error.message : "Analysis failed."
      );
    } finally {
      setLoading(false);
    }
  }

  async function importResults(file?: File) {
    if (!file) return;

    try {
      const result = JSON.parse(await file.text());
      setData(result);
      setStatus("Analysis results imported.");
    } catch {
      setStatus("Invalid analysis JSON.");
    }
  }

  return (
    <main className="dashboard">
      <header className="top">
        <div>
          <div className="eyebrow">
            COMPUTATIONAL BIOPHYSICS / STRUCTURAL BIOLOGY
          </div>
          <h1>MD-StructML</h1>
          <p>Molecular Dynamics Analysis Workbench</p>
        </div>
        <span className="status">{status}</span>
      </header>

      <section className="upload">
        <h2><FlaskConical size={19} /> Trajectory analysis</h2>

        <label>Topology file (PDB / GRO)</label>
        <input
          type="file"
          accept=".pdb,.gro"
          onChange={e => setTopology(e.target.files?.[0] || null)}
        />

        <label>Trajectory file (XTC / TRR / DCD)</label>
        <input
          type="file"
          accept=".xtc,.trr,.dcd"
          onChange={e => setTrajectory(e.target.files?.[0] || null)}
        />

        <label>Frame stride</label>
        <input
          type="number"
          min="1"
          value={stride}
          onChange={e => setStride(Math.max(1, Number(e.target.value)))}
        />

        <label>Analysis API URL</label>
        <input
          type="url"
          placeholder="https://your-python-api.com"
          value={api}
          onChange={e => setApi(e.target.value)}
        />

        <button onClick={analyze} disabled={loading}>
          <Activity size={16} />
          {loading ? "Analyzing..." : "Run analysis"}
        </button>

        <label className="import">
          <Upload size={16} /> Import previous analysis JSON
          <input
            type="file"
            accept=".json"
            onChange={e => importResults(e.target.files?.[0])}
          />
        </label>
      </section>

      <nav className="tabs">
        {["overview", "flexibility", "conformations"].map(item => (
          <button
            key={item}
            onClick={() => setTab(item)}
            className={tab === item ? "selected" : ""}
          >
            {item}
          </button>
        ))}
      </nav>

      {tab === "overview" && (
        <>
          <h2>Simulation metrics</h2>
          <div className="metrics">
            <article>
              <Activity />
              <h3>Mean RMSD</h3>
              <strong>{data.summary.mean_rmsd_A.toFixed(2)} Å</strong>
            </article>

            <article>
              <Atom />
              <h3>Radius of gyration</h3>
              <strong>{data.summary.mean_rg_nm.toFixed(3)} nm</strong>
            </article>

            <article>
              <Layers />
              <h3>Mean SASA</h3>
              <strong>{data.summary.mean_sasa_nm2.toFixed(2)} nm²</strong>
            </article>

            <article>
              <BrainCircuit />
              <h3>Hydrogen bonds</h3>
              <strong>{data.summary.mean_hbonds.toFixed(1)}</strong>
            </article>
          </div>

          <section className="chart-card">
            <h2>RMSD versus simulation time</h2>
            <ResponsiveContainer width="100%" height={300}>
              <LineChart data={data.metrics}>
                <CartesianGrid strokeDasharray="3 3" />
                <XAxis dataKey="time_ns" />
                <YAxis />
                <Tooltip />
                <Line
                  dataKey="rmsd_A"
                  stroke="#65c9b5"
                  dot={false}
                  name="RMSD (Å)"
                />
              </LineChart>
            </ResponsiveContainer>
          </section>

          <section className="chart-card">
            <h2>Scientific interpretation</h2>
            {data.interpretation.map((note, i) => (
              <p key={i}>• {note}</p>
            ))}
          </section>
        </>
      )}

      {tab === "flexibility" && (
        <section className="chart-card">
          <h2>Residue flexibility (RMSF)</h2>
          <ResponsiveContainer width="100%" height={350}>
            <AreaChart data={data.rmsf}>
              <CartesianGrid strokeDasharray="3 3" />
              <XAxis dataKey="residue" />
              <YAxis />
              <Tooltip />
              <Area
                dataKey="rmsf_A"
                stroke="#d9ad69"
                fill="#d9ad69"
                fillOpacity={0.2}
                name="RMSF (Å)"
              />
            </AreaChart>
          </ResponsiveContainer>
        </section>
      )}

{tab === "conformations" && (
  <section className="chart-card">
    <h2>Conformational Landscape</h2>

    <p>
      Principal Component Analysis of protein
      conformational dynamics.
    </p>

    <div className="chart">
      <ResponsiveContainer width="100%" height={380}>
        <ScatterChart
          margin={{
            top: 20,
            right: 25,
            bottom: 25,
            left: 15
          }}
        >
          <CartesianGrid strokeDasharray="3 3" />

          <XAxis
            type="number"
            dataKey="pc1"
            name="PC1"
            label={{
              value: "Principal Component 1",
              position: "insideBottom",
              offset: -15
            }}
          />

          <YAxis
            type="number"
            dataKey="pc2"
            name="PC2"
            label={{
              value: "Principal Component 2",
              angle: -90,
              position: "insideLeft"
            }}
          />

          <ZAxis range={[55, 55]} />

          <Tooltip
            cursor={{ strokeDasharray: "3 3" }}
            formatter={(value: number) =>
              Number(value).toFixed(4)
            }
          />

          <Legend />

          <Scatter
            name="Cluster 0"
            data={data.pca.filter(p => p.cluster === 0)}
            fill="#65c9b5"
          />

          <Scatter
            name="Cluster 1"
            data={data.pca.filter(p => p.cluster === 1)}
            fill="#d9ad69"
          />

          <Scatter
            name="Cluster 2"
            data={data.pca.filter(p => p.cluster === 2)}
            fill="#a78bfa"
          />

        </ScatterChart>
      </ResponsiveContainer>
    </div>

    <div className="cluster-note">
      <h3>Conformational clustering</h3>

      <p>
        Silhouette score:{" "}
        {data.summary.silhouette === null
          ? "Not available"
          : data.summary.silhouette.toFixed(3)}
      </p>

      <p>
        Each point represents one analyzed trajectory frame.
        Colors indicate exploratory K-means cluster assignments.
      </p>

      <p>
        Cluster separation does not independently establish
        biologically distinct conformational states.
      </p>
    </div>
  </section>
)}
          <p>
            Silhouette score: {
              data.summary.silhouette == null
                ? "Not available"
                : data.summary.silhouette.toFixed(3)
            }
          </p>
        </section>
      )}

      <footer>
        Research prototype · Synthetic demo data is not experimental evidence.
      </footer>
    </main>
  );
              }

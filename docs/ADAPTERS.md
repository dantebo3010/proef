# Writing an adapter

Adapters implement one (or more) of the five core protocols from
`proef.core.interfaces`. They live anywhere; core discovers them via
entry points or you construct them directly.

Rules (enforced in review):

1. Import core only through `proef.core` — never another adapter.
2. Declare capabilities explicitly; don't claim what you don't implement.
3. Stamp `model_version` / instrument identity on every result (P5 provenance).
4. Physical actions never happen in `BioTool` — only `LabAdapter`, and only
   via the `LabGateway` (P6).

## LabAdapter (the IAL)

```python
from proef.core.contracts import AssayResult, Envelope, ProtocolSubmission, RunStatus, InstrumentInfo

class MyRobotLab:
    name = "my-robot"

    def list_capabilities(self) -> dict:
        return {"assays": ["binding"], "throughput": {"plates_per_day": 10}, "bsl_max": 1}

    def submit_protocol(self, protocol: ProtocolSubmission) -> str:
        return self._robot.enqueue(compile(protocol))   # run_id

    def get_status(self, run_id: str) -> str:
        return self._robot.status(run_id)               # queued|running|done|failed|cancelled

    def fetch_results(self, run_id: str) -> AssayResult:
        raw = self._robot.results(run_id)
        return AssayResult(                              # normalize to the contract
            envelope=Envelope(experiment_branch_id="my-robot"),
            protocol_id=run_id,
            instrument=InstrumentInfo(adapter=self.name, instrument_id=self._id),
            status=RunStatus.completed,
            measurements=self._normalize(raw),
        )

    def cancel(self, run_id: str) -> None:
        self._robot.cancel(run_id)
```

Agents never call this directly — register it with `LabGateway(lab, safety, store, actor)`
and hand agents the gateway. Unsafe protocols are rejected with a reason before
your adapter ever sees them (P6).

## ModelProvider

```python
class MyProvider:
    name = "my-provider"
    model_version = "mine-2026-01"          # pinned, stamped on results (P5)

    def generate(self, invocation, prompt, **kw) -> ToolResult: ...
    def predict(self, invocation, kind, payload) -> ToolResult: ...
```

`proef/adapters/models/openai_compat.py` is the reference — copy it. Its
offline stub mode (deterministic text when no `base_url` is set) applies only
to the hand-written workflow path (`proef campaign run`) and the MCP
`generate_candidates` tool (used by CI, P8). Model-proposed campaigns
(`proef campaign auto` with `hypothesis_source: agent`) deliberately have no
stub: launching without a configured model is refused via
`proef/adapters/models/from_env.py`.

## BioTool

```python
class MyDocking:
    name = "my-docking"
    capabilities = (ToolName.sim_docking,)   # declare exactly what you serve

    def invoke(self, invocation: ToolInvocation) -> ToolResult: ...
```

Register on a `Registry` (`registry.register_tool(...)`) or expose via the
`proef.tools` entry point group. Resolution is capability → implementation.

## ProvenanceStore

`SqliteProvenanceStore` is the reference: append computes `record_hash` from
the previous record in the branch. Postgres/WORM implementations must keep the
chain verifiable and append-only.

## Publish via entry points

```toml
[project.entry-points."proef.labs"]
my-robot = "my_org.labs:MyRobotLab"
```

`Registry().load_entry_points()` picks these up; missing optional deps skip
silently, never fatally.

## Real device adapters (reference implementations)

MCP instrument servers (S-T4): `proef.mcp_instrument.McpLabAdapter`
drives any MCP-speaking instrument server as a LabAdapter — capabilities
come from the server's declared typed tool schemas, only `readOnlyHint`
tools auto-run, and mutating verbs (tare, calibrate, set_temperature)
are operator-only. Verified live against two unmodified PyPI servers
(`labmcp-mettler-toledo`, `labmcp-ika` — K-Dense LabMCP, Apache-2.0 —
thanks to them for the manuals-in-code). New instrument family = one
declared profile dict + one test; do not hand-write per-vendor drivers.

Two production-shaped adapters ship in-tree:

- **`adapters/lab/opentrons.py`** — Opentrons OT-2/Flex over the robot HTTP API
  (port 31950). The **Make** step of DMTA: compiles `ProtocolSubmission` into an
  Opentrons Python protocol, uploads, plays the run, polls status.  **AUDIT (Oct 10, resolved same day): payloads are now pinned to the
  published v3 contract (Opentrons/opentrons-integration-tools http-api
  docs) and CI-verified against a spec-conformant simulated robot
  (`proef.adapters.lab.ot2_sim.SimulatedRobot`) that rejects
  contract violations the way a robot would. Hardware session remains
  S-T4 confirmation, not contract discovery.**
- **`adapters/lab/plate_reader_share.py`** — for readers configured to
  **auto-export completed reads to a network share** (Biotek Gen5, SoftMax Pro,
  SpectraMax...). Submit registers the expected run; `fetch_results` waits for
  the newest export and parses it with `labread` (autodetect, controls, IC50,
  Z' QC).

Both follow the P8 pattern: **CI runs against injected/recorded transports and
generated export files** — no hardware needed to develop or test. When you
connect hardware, only the transport changes.

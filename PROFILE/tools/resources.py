"""Read-only views of a session's model, profiles and background jobs (spec 07)."""
from ..app import mcp
from ..locking import resource_session_locked
from ..session_manager import ensure_session


@mcp.resource(
    uri="profile://session/{session_id}/model",
    name="Session model",
    title="PROFILE session model",
    description="The generic model loaded in a session: size, revision, outputs, settings and origin.",
    mime_type="text/markdown",
)
@resource_session_locked
def session_model_resource(session_id: str) -> str:
    """Summarize the session's generic model."""
    session = ensure_session(session_id)
    model = session.model
    if model is None:
        return f"# Session {session.session_id}\n\nNo model loaded. Call load_model() or import_maboss_handoff()."
    kinds = ", ".join(f"{len(model.names(kind=kind))} {kind}" for kind in ("input", "constant", "regulated"))
    return "\n".join([
        f"# Model of session {session.session_id}",
        "",
        f"- Revision: {model.revision}",
        f"- Nodes: {len(model.nodes)} ({kinds})",
        f"- Declared outputs: {', '.join(model.declared_outputs[:100]) or 'none'}",
        f"- Without $u_/$d_ parameters: {len(model.without_rate_parameters)}",
        f"- Settings: {', '.join(f'{key}={value:g}' for key, value in model.settings.items())}",
        f"- Origin: {model.source_manifest_path or model.bnd_path}",
    ])


@mcp.resource(
    uri="profile://session/{session_id}/profiles",
    name="Session profiles",
    title="PROFILE session profiles",
    description="The patient profiles loaded in a session, with kinds, sizes and hashes.",
    mime_type="text/markdown",
)
@resource_session_locked
def session_profiles_resource(session_id: str) -> str:
    """List the session's profiles."""
    session = ensure_session(session_id)
    lines = [f"# Profiles of session {session.session_id}", ""]
    lines += [
        f"- **{profile.name}** ({profile.kind}): {len(profile.frame)} patients, {profile.frame.shape[1]} node "
        f"columns, sha256 {profile.content_hash}"
        for profile in session.profiles.values()
    ] or ["No profiles loaded. Call load_profile()."]
    return "\n".join(lines)


@mcp.resource(
    uri="profile://session/{session_id}/runs",
    name="Session runs",
    title="PROFILE session runs",
    description="The cohort runs and treatment screens of a session and their states.",
    mime_type="text/markdown",
)
@resource_session_locked
def session_runs_resource(session_id: str) -> str:
    """List the session's cohort runs and screens."""
    session = ensure_session(session_id)
    jobs = [*session.runs.values(), *session.screens.values()]
    lines = [f"# Runs of session {session.session_id}", ""]
    lines += [
        f"- {job.label} `{job.run_id}`: {job.state}" + (f" ({job.error})" if job.error else "")
        + f"; follow with {job.status_tool}"
        for job in jobs
    ] or ["No cohort run or screen yet."]
    return "\n".join(lines)

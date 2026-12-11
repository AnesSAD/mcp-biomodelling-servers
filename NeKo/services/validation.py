"""Compare the user's recorded validation with the network as it is now."""

from __future__ import annotations

from typing import Literal

from mcp_biomodelling_servers.structured_outputs import StructuredOutputModel


class ValidationStatus(StructuredOutputModel):
    status: Literal["never_validated", "validated", "changed_since_validation"]
    validated_state_id: int | None = None
    statement: str | None = None
    recorded_at: str | None = None


def validation_status(sess, state_id: int | None) -> ValidationStatus:
    record = sess.validation
    if not record or record["network_id"] != sess.network_id:
        return ValidationStatus(status="never_validated")
    return ValidationStatus(
        status="validated" if record["state_id"] == state_id else "changed_since_validation",
        validated_state_id=record["state_id"], statement=record["statement"],
        recorded_at=record["recorded_at"],
    )


def validation_warning(status: ValidationStatus, state_id: int | None) -> str | None:
    if status.status == "validated":
        return None
    if status.status == "never_validated":
        return "The user has not validated this network (see show_network and record_validation)."
    return (
        f"The network changed after the user validated it: validated state "
        f"{status.validated_state_id}, exported state {state_id}."
    )

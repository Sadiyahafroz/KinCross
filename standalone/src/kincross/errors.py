"""Error types. Every error the package raises on purpose is a KinCROSSError with a short stable `code`
(for scripts) and a plain-language `message` that says what to do (for people)."""

CODES = {
    "UNKNOWN_KINASE": "kinase is not one of the supported kinases",
    "RESIDUE_MISMATCH": "the residue letter you gave does not match the sequence at that position",
    "INVALID_POSITION": "position is not an integer, or lies outside the protein",
    "NOT_STY": "the residue at that position is not Ser, Thr or Tyr",
    "INVALID_SEQUENCE": "sequence contains characters other than the 20 standard amino acids",
    "UNSUPPORTED_LENGTH": "protein is shorter or longer than the supported range",
    "STRUCTURE_NOT_FOUND": "no AlphaFold model exists for this accession (or no structure was supplied)",
    "STRUCTURE_UNREADABLE": "structure file could not be read or does not match the sequence",
    "NETWORK_ERROR": "an online service (AlphaFold DB, UniProt, or the data repository) could not be reached",
    "MISSING_DEPENDENCY": "Foldseek or the SaProt weights were not found",
    "CHECKPOINT_UNAVAILABLE": "model checkpoint file not found",
    "CHECKPOINT_HASH_MISMATCH": "model checkpoint does not match the released sha256",
    "GPU_MEMORY": "not enough GPU memory",
    "INVALID_INPUT": "malformed request",
    "INTERNAL": "unexpected error",
}


class KinCROSSError(Exception):
    def __init__(self, code, message):
        super().__init__(f"[{code}] {message}")
        self.code = code
        self.msg = message


_STATUS = {400: "INVALID_INPUT", 404: "STRUCTURE_NOT_FOUND", 422: "STRUCTURE_UNREADABLE", 500: "MISSING_DEPENDENCY",
           502: "NETWORK_ERROR", 504: "NETWORK_ERROR"}


class EmbedError(KinCROSSError):
    """Raised by the embedding code. Kept with the (status, message) signature of the portable scorer."""
    def __init__(self, status, msg, code=None):
        super().__init__(code or _STATUS.get(status, "INTERNAL"), msg)
        self.status = status

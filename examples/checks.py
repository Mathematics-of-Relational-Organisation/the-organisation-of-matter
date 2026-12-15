"""Finite matrix and conversion checks for Volume VII."""
from matter import run as conversion
from exchange import run as exchange
from diagnostics import run as diagnostics
from diagrams import run as diagrams


if __name__ == "__main__":
    exchange()
    conversion()
    diagnostics()
    diagrams()

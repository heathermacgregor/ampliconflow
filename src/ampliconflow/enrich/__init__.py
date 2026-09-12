"""Optional enrichment: publications, environment, geo-from-publication.

Only publications is built: `PublicationFinder` finds the papers a study's data was
published in (Europe PMC, then PubMed), keeping every response raw and cached before it is
parsed. Environment and geo-from-publication are the next increments.
"""

from .publications import Publication, PublicationFinder

__all__ = ["Publication", "PublicationFinder"]

''' pss-export: exports of the Plant Stress Signalling (PSS) knowledge graph (SKM) to models and networks.

Start with :class:`~pss_export.pss.pss_adapter.PSSAdapter` (imported as ``pss_export.PSSAdapter``), or write several
formats of a selection into a folder with :func:`~pss_export.folder.export_to_folder`; the formats are listed in
:data:`pss_export.formats.FORMATS`.

pss-export reports what it does (progress, data it skips) through :mod:`logging`, under the logger ``pss_export``,
and prints nothing itself: to see it, configure logging, e.g. ``logging.basicConfig(level=logging.INFO)``.
The ``pss-export`` command shows it. '''
import logging

from pss_export.pss.pss_adapter import PSSAdapter
from pss_export.folder import export_to_folder

# a library: silent unless the application configures logging (not even warnings through logging's last resort)
logging.getLogger(__name__).addHandler(logging.NullHandler())

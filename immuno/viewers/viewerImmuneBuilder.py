# **************************************************************************
# *
# * Unidad de Bioinformatica of Centro Nacional de Biotecnologia, CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# * All comments concerning this program package may be sent to the
# * e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************
"""
Viewer for ProtImmuneBuilder: opens the predicted model in PyMOL coloured by B-factor,
which ImmuneBuilder fills with the per-residue estimated error.
"""

import os

import pyworkflow.viewer as pwviewer
from pyworkflow.protocol import params

from pwchem.viewers.viewers_data import PyMolViewer

from ..protocols import ProtImmuneBuilder


class ViewerImmuneBuilder(pwviewer.ProtocolViewer):
    """Visualizes the ImmuneBuilder model in PyMOL coloured by B-factor (estimated error)."""

    _label = 'ImmuneBuilder viewer'
    _targets = [ProtImmuneBuilder]
    _environments = [pwviewer.DESKTOP_TKINTER]

    def _defineParams(self, form):
        form.addSection(label='Visualization of ImmuneBuilder results')
        group = form.addGroup('Predicted structure')
        group.addParam('displayPyMol', params.LabelParam,
                       label='Display model in PyMOL (coloured by B-factor): ',
                       help='Opens the top-ranked refined model in PyMOL coloured by B-factor. ImmuneBuilder '
                            'stores the estimated error (in angstroms) of each residue as B-factor: blue is '
                            'low error (reliable), red is high error (usually the CDR loops).')

    def _getVisualizeDict(self):
        return {'displayPyMol': self._showPyMol}

    def _showPyMol(self, e=None):
        modelFile = self.protocol.getModelFile()
        pmlFile = os.path.abspath(self.protocol._getExtraPath('model_bfactor.pml'))
        with open(pmlFile, 'w') as f:
            f.write(f'load {modelFile}, immunebuilder_model\n')
            f.write('hide everything\n')
            f.write('show cartoon, immunebuilder_model\n')
            f.write('spectrum b, blue_white_red, immunebuilder_model\n')
            f.write('zoom immunebuilder_model\n')
        return PyMolViewer(project=self.getProject())._visualize(pmlFile, cwd=os.path.dirname(pmlFile))

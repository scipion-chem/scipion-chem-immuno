# **************************************************************************
# *
# * Authors:     Daniel Del Hoyo (ddelhoyo@cnb.csic.es)
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************

from .protocol_epitope_evaluations import ProtIIITDEvaluations
from .protocol_epitope_prediction import ProtIIITDEpitopePrediction
from .protocol_lanlcatnap_crossref import ProtLANLCATNAPCrossref
from .protocol_vaxignML_prediction import ProtVaxignMLEpitopeEvaluation
from .protocol_epidope import ProtEpiDopePrediction
from .protocol_scannet import ProtScanNetPrediction
from .protocol_discotope import ProtDiscoTopePrediction
from .protocol_tmbed_predict import ProtTMbedPredict
from .protocol_signalp import ProtSignalPPrediction
from .protocol_epitope_construct import ProtEpitopeConstructAssembly
from .protocol_iapred import ProtIApredPrediction
from .protocol_netcleave import ProtNetCleavePrediction
from .protocol_stackglyembed import ProtStackGlyEmbedPrediction

from .protocol_immunebuilder import ProtImmuneBuilder

from .protocol_anarci import ProtAnarci

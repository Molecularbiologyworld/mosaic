"""Whole-cell proteomics page."""

import streamlit as st

from mosaic.config import ASSAYS
from mosaic.io import proteomics
from mosaic.views.de_view import render

st.set_page_config(page_title=ASSAYS["proteomics_wc"].label, layout="wide")
render("proteomics_wc", proteomics)

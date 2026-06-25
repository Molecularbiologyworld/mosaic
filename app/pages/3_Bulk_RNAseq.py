"""Bulk RNA-seq page."""

import streamlit as st

from mosaic.config import ASSAYS
from mosaic.io import rnaseq
from mosaic.views.de_view import render

st.set_page_config(page_title=ASSAYS["rnaseq"].label, layout="wide")
render("rnaseq", rnaseq)

"""Glycan analysis page."""

import streamlit as st

from mosaic.config import ASSAYS
from mosaic.views.glycan import render

st.set_page_config(page_title=ASSAYS["glycan"].label, layout="wide")
render()

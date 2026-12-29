"""Folders used by all scripts. Set AIFI_DATA to keep the downloaded data elsewhere."""
import os
ROOT_DIR=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); HERE=os.path.join(ROOT_DIR,'code','')
DATA=os.path.join(os.environ.get('AIFI_DATA',os.path.join(ROOT_DIR,'data')),''); OUT=os.path.join(os.environ.get('AIFI_RESULTS',os.path.join(ROOT_DIR,'results')),'')

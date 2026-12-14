"""Deployment boundary checks. All remote clients are replaced by local fixtures."""
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from bioagent import web
from bioagent.transport import Demo


class Deployment(unittest.TestCase):
    def test_no_author_recipient(self):
        with patch.dict(os.environ,{},clear=True):
            self.assertEqual(web.Feedback().public()['recipient'],'')
            self.assertFalse(web.Feedback().direct)

    def test_local_does_not_use_cloud_even_if_configured(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(web,'Live') as client, \
                patch.dict(os.environ,{'BIOAGENT_WEB_DUMATE_KEY':'test-only'}):
            root=Path(tmp)
            job=web.execute(root,web.prepare(root,'请汇总 GSE18508 的样本分组和文库大小。'))
            self.assertEqual(job['status'],'done')
            client.assert_not_called()

    def test_opt_in_uses_web_key_without_persisting_it(self):
        with tempfile.TemporaryDirectory() as tmp, patch.dict(os.environ,{'BIOAGENT_WEB_DUMATE_KEY':'web-test-sentinel','DUMATE_API_KEY':'unused-cli-test'}):
            root=Path(tmp)
            info=web.prepare(root,'请汇总 GSE18508 的样本分组和文库大小。')
            info['cloud']=True
            with patch.object(web,'Live', return_value=Demo(root)) as client:
                job=web.execute(root,info)
                client.assert_called_once_with('web-test-sentinel')
            self.assertEqual(job['status'],'done')
            self.assertIn('GSE18508',job['answer'])
            for path in root.rglob('*.json'):
                self.assertNotIn('web-test-sentinel',path.read_text())

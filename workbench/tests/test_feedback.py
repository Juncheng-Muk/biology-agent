"""Feedback transport checks. No actual mail is sent."""
import json
import os
import smtplib
import unittest
from unittest.mock import patch
from bioagent.feedback import Feedback, compose, DEFAULT_RECIPIENT


SAMPLE = dict(kind='功能异常', area='核酸数据分析', message='在 RNA-seq 中选择分组。\n未显示预览。', contact='test@example.org')
CONFIG = dict(BIOAGENT_SMTP_HOST='mail.example.invalid', BIOAGENT_SMTP_FROM='test@example.org',
              BIOAGENT_SMTP_PASSWORD='not-a-real-password', BIOAGENT_FEEDBACK_TO='inbox@example.org')


class FeedbackTests(unittest.TestCase):
    def test_default_mail_client(self):
        with patch.dict(os.environ, {}, clear=True), patch('smtplib.SMTP_SSL') as smtp:
            service = Feedback()
            self.assertEqual(service.public()['recipient'],DEFAULT_RECIPIENT)
            self.assertFalse(service.public()['direct'])
            self.assertEqual(service.send(SAMPLE)[1],503)
            smtp.assert_not_called()

    def test_sender_control(self):
        with patch.dict(os.environ,CONFIG),patch('smtplib.SMTP_SSL') as smtp:
            service=Feedback()
            public=json.dumps(service.public())
            for name in ('BIOAGENT_SMTP_HOST','BIOAGENT_SMTP_FROM','BIOAGENT_SMTP_PASSWORD'):
                self.assertNotIn(CONFIG[name],public)
            self.assertTrue(service.public()['direct'])
            self.assertEqual(service.send(SAMPLE),({'accepted':True},200))
            session=smtp.return_value.__enter__.return_value
            send=session.send_message.call_args
            self.assertEqual(send.kwargs['to_addrs'],['inbox@example.org'])
            msg=send.args[0]
            self.assertIn('核酸数据分析',str(msg['Subject']))
            self.assertEqual(msg['Reply-To'],SAMPLE['contact'])
            self.assertIn(SAMPLE['message'],msg.get_content())
            self.assertFalse(msg.is_multipart())
            self.assertEqual(service.send(SAMPLE)[1],429)
            session.send_message.assert_called_once()

    def test_wrong_fields(self):
        for change in (dict(message=' '),dict(message='a'*601),dict(contact='x@y.io\nBcc: z@q.io'),
                       dict(to='other@example.org'),dict(kind='invalid'),dict(area='\n'),dict(attachment='x')):
            with self.subTest(change=change),self.assertRaises(ValueError):
                compose(dict(SAMPLE,**change))
        self.assertEqual(compose(dict(SAMPLE,contact=''))[1],SAMPLE['message'])

    def test_error_redaction(self):
        with patch.dict(os.environ,CONFIG),patch('smtplib.SMTP_SSL',side_effect=smtplib.SMTPException('private')):
            value,status=Feedback().send(SAMPLE)
            self.assertEqual(status,502)
            self.assertNotIn('private',str(value))
            self.assertNotIn('accepted',value)

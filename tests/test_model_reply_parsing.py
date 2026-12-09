import sys
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
import dispatch


class ModelReplyParsingTests(unittest.TestCase):
    def test_truncated_reply_is_a_clear_error_not_attributeerror(self):
        # The real failure: a long ligand list cut off mid-string, no closing brace.
        raw = '{\n "actions": ["dock"],\n "disease": null,\n "target": ["APP", "PSEN2"],\n "ligand": [\n "Propane, 1,1-diethoxy-2-methyl-",\n "Decane",\n "1-Methyl-3,5-'
        with self.assertRaises(dispatch.ModelReplyError) as cm:
            dispatch.extract_model_json(raw)
        self.assertIn('cut off', str(cm.exception))

    def test_empty_and_no_json_raise_model_reply_error(self):
        for raw in (None, '', 'Sorry, I cannot do that.'):
            with self.assertRaises(dispatch.ModelReplyError):
                dispatch.extract_model_json(raw)

    def test_fenced_json_is_read(self):
        raw = '```json\n{"actions": ["dock"], "target": ["APP"], "ligand": ["Decane"]}\n```'
        self.assertEqual(dispatch.extract_model_json(raw)['ligand'], ['Decane'])

    def test_complete_long_list_is_read_unchanged(self):
        names = [f'compound {i}, 1,1-dimethyl-' for i in range(68)]
        import json
        raw = json.dumps({'actions': ['dock'], 'ligand': names})
        self.assertEqual(dispatch.extract_model_json(raw)['ligand'], names)

    def test_non_object_json_rejected(self):
        with self.assertRaises(dispatch.ModelReplyError):
            dispatch.extract_model_json('{"a": 1} trailing } {')

    def test_budget_scales_with_pasted_list_and_is_capped(self):
        self.assertEqual(dispatch.reply_token_budget('dock 1NFK with aspirin'), 900)
        pasted = 'x' * 2500        # about the size of the 68-name list
        self.assertGreater(dispatch.reply_token_budget(pasted), 2500)
        self.assertEqual(dispatch.reply_token_budget('x' * 100000), 4096)


class EmptyReplyTests(unittest.TestCase):
    """A reasoning model can spend its whole budget thinking and return no text."""

    def _resp(self, content, finish='stop'):
        from unittest import mock
        r = mock.Mock(status_code=200)
        r.raise_for_status = lambda: None
        r.json = lambda: {'choices': [{'message': {'content': content}, 'finish_reason': finish}]}
        return r

    def test_empty_content_falls_back_then_reports_clearly(self):
        from unittest import mock
        import llm_client
        llm = llm_client.LLM('groq', 'k')
        with mock.patch.object(llm_client.requests, 'post',
                               return_value=self._resp('', 'length')) as post:
            with self.assertRaises(RuntimeError) as cm:
                llm.chat('sys', 'user', max_tokens=900)
        self.assertIn('empty reply', str(cm.exception))
        self.assertIn('length', str(cm.exception))
        self.assertGreater(post.call_count, 1)      # tried the fallback models too

    def test_empty_first_model_then_good_fallback(self):
        from unittest import mock
        import llm_client
        llm = llm_client.LLM('groq', 'k')
        with mock.patch.object(llm_client.requests, 'post',
                               side_effect=[self._resp('', 'length'), self._resp('{"a": 1}')]):
            self.assertEqual(llm.chat('s', 'u'), '{"a": 1}')

    def test_gpt_oss_gets_low_reasoning_and_headroom_others_do_not(self):
        from unittest import mock
        import llm_client
        llm = llm_client.LLM('groq', 'k')
        with mock.patch.object(llm_client.requests, 'post',
                               return_value=self._resp('ok')) as post:
            llm.chat('s', 'u', max_tokens=900)
        sent = post.call_args.kwargs['json']
        self.assertEqual(sent['reasoning_effort'], 'low')
        self.assertEqual(sent['max_tokens'], 900 + 1024)
        oai = llm_client.LLM('openai', 'k')
        with mock.patch.object(llm_client.requests, 'post',
                               return_value=self._resp('ok')) as post:
            oai.chat('s', 'u', max_tokens=900)
        sent = post.call_args.kwargs['json']
        self.assertNotIn('reasoning_effort', sent)
        self.assertEqual(sent['max_tokens'], 900)


if __name__ == '__main__':
    unittest.main()

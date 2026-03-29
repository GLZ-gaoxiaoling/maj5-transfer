import numpy as np
import scipy.io.wavfile as wav
from scipy.fft import fft
import sys
import base64
import subprocess
import os
import tempfile


class ReedSolomon:
    def __init__(self, nsym=10):
        self.nsym = nsym
        self.gf_exp = [0] * 512
        self.gf_log = [0] * 256
        self._init_galois_field()
    
    def _init_galois_field(self):
        x = 1
        for i in range(255):
            self.gf_exp[i] = x
            self.gf_exp[i + 255] = x
            self.gf_log[x] = i
            x <<= 1
            if x & 256:
                x ^= 285
    
    def gf_mul(self, x, y):
        if x == 0 or y == 0:
            return 0
        return self.gf_exp[self.gf_log[x] + self.gf_log[y]]
    
    def gf_div(self, x, y):
        if y == 0:
            raise ValueError("Division by zero")
        if x == 0:
            return 0
        return self.gf_exp[self.gf_log[x] + 255 - self.gf_log[y]]
    
    def gf_poly_mul(self, p, q):
        r = [0] * (len(p) + len(q) - 1)
        for j in range(len(q)):
            for i in range(len(p)):
                r[i + j] ^= self.gf_mul(p[i], q[j])
        return r
    
    def gf_poly_eval(self, p, x):
        y = p[0]
        for i in range(1, len(p)):
            y = self.gf_mul(y, x) ^ p[i]
        return y
    
    def rs_generator_poly(self):
        g = [1]
        for i in range(self.nsym):
            g = self.gf_poly_mul(g, [1, self.gf_exp[i]])
        return g
    
    def rs_encode_msg(self, msg_in):
        gen = self.rs_generator_poly()
        msg_out = [0] * (len(msg_in) + self.nsym)
        msg_out[:len(msg_in)] = msg_in
        
        for i in range(len(msg_in)):
            coef = msg_out[i]
            if coef != 0:
                for j in range(1, len(gen)):
                    msg_out[i + j] ^= self.gf_mul(gen[j], coef)
        
        msg_out[:len(msg_in)] = msg_in
        return msg_out
    
    def rs_calc_syndromes(self, msg):
        synd = [0] * self.nsym
        for i in range(self.nsym):
            synd[i] = self.gf_poly_eval(msg, self.gf_exp[i])
        return synd
    
    def rs_check_syndromes(self, synd):
        return all(s == 0 for s in synd)
    
    def rs_find_errata_locator(self, e_pos):
        e_loc = [1]
        for i in e_pos:
            e_loc = self.gf_poly_mul(e_loc, [self.gf_exp[i], 1])
        return e_loc
    
    def rs_find_error_evaluator(self, synd, err_loc):
        _, remainder = self.gf_poly_div(self.gf_poly_mul(synd[::-1], err_loc), [1] + [0] * (len(err_loc) - 1))
        return remainder[:-1]
    
    def gf_poly_div(self, dividend, divisor):
        msg_out = list(dividend)
        for i in range(len(dividend) - len(divisor) + 1):
            coef = msg_out[i]
            if coef != 0:
                for j in range(1, len(divisor)):
                    if divisor[j] != 0:
                        msg_out[i + j] ^= self.gf_mul(divisor[j], coef)
        separator = -len(divisor) + 1
        return msg_out[:separator], msg_out[separator:]
    
    def rs_forney_syndromes(self, synd, pos, nmess):
        fsynd = list(synd)
        for i, p in enumerate(pos):
            x = self.gf_exp[nmess - 1 - p]
            for j in range(len(fsynd) - 1):
                fsynd[j] = self.gf_mul(fsynd[j], x) ^ fsynd[j + 1]
            fsynd.pop()
        return fsynd
    
    def rs_correct_errata(self, msg_in, synd, err_pos):
        coef_pos = [len(msg_in) - 1 - p for p in err_pos]
        err_loc = self.rs_find_errata_locator(coef_pos)
        err_eval = self.rs_find_error_evaluator(synd[::-1], err_loc)
        
        X = []
        for i in range(len(coef_pos)):
            l = 255 - coef_pos[i]
            X.append(self.gf_exp[l])
        
        E = [0] * len(msg_in)
        for i, Xi in enumerate(X):
            Xi_inv = self.gf_div(1, Xi)
            err_loc_prime_tmp = []
            for j in range(len(X)):
                if j != i:
                    err_loc_prime_tmp.append(1 ^ self.gf_mul(Xi_inv, X[j]))
            err_loc_prime = 1
            for x in err_loc_prime_tmp:
                err_loc_prime = self.gf_mul(err_loc_prime, x)
            y = self.gf_poly_eval(err_eval[::-1], Xi_inv)
            y = self.gf_mul(Xi, y)
            if err_loc_prime == 0:
                raise ValueError("Could not find error magnitude")
            magnitude = self.gf_div(y, err_loc_prime)
            E[err_pos[i]] = magnitude
        
        msg_out = [a ^ b for a, b in zip(msg_in, E)]
        return msg_out
    
    def rs_find_errors(self, synd, nmess):
        err_loc = [1]
        old_loc = [1]
        for i in range(self.nsym):
            K = i
            delta = synd[i]
            for j in range(1, len(err_loc)):
                delta ^= self.gf_mul(err_loc[j], synd[i - j])
            old_loc = old_loc + [0]
            if delta != 0:
                if len(old_loc) > len(err_loc):
                    new_loc = self.gf_poly_scale(old_loc, delta)
                    old_loc = self.gf_poly_scale(err_loc, self.gf_div(1, delta))
                    err_loc = new_loc
                err_loc = self.gf_poly_add(err_loc, self.gf_poly_scale(old_loc, delta))
        while len(err_loc) > 0 and err_loc[0] == 0:
            err_loc.pop(0)
        errs = len(err_loc) - 1
        if errs * 2 > self.nsym:
            raise ValueError("Too many errors to correct")
        
        err_pos = []
        for i in range(nmess):
            if self.gf_poly_eval(err_loc, self.gf_exp[i]) == 0:
                err_pos.append(nmess - 1 - i)
        
        if len(err_pos) != errs:
            raise ValueError("Too many (or few) errors found")
        return err_pos
    
    def gf_poly_scale(self, p, x):
        return [self.gf_mul(p[i], x) for i in range(len(p))]
    
    def gf_poly_add(self, p, q):
        r = [0] * max(len(p), len(q))
        for i in range(len(p)):
            r[i + len(r) - len(p)] = p[i]
        for i in range(len(q)):
            r[i + len(r) - len(q)] ^= q[i]
        return r
    
    def encode(self, data):
        data_bytes = bytearray(data)
        chunk_size = 255 - self.nsym
        encoded = bytearray()
        
        for i in range(0, len(data_bytes), chunk_size):
            chunk = data_bytes[i:i + chunk_size]
            padded = chunk + b'\x00' * (chunk_size - len(chunk))
            rs_encoded = self.rs_encode_msg(list(padded))
            encoded.extend(rs_encoded)
        
        return bytes(encoded)
    
    def decode(self, data):
        data_bytes = bytearray(data)
        chunk_size = 255
        decoded = bytearray()
        original_size = None
        
        for i in range(0, len(data_bytes), chunk_size):
            chunk = data_bytes[i:i + chunk_size]
            if len(chunk) < chunk_size:
                chunk = chunk + b'\x00' * (chunk_size - len(chunk))
            
            msg = list(chunk)
            synd = self.rs_calc_syndromes(msg)
            
            if not self.rs_check_syndromes(synd):
                try:
                    err_pos = self.rs_find_errors(synd, chunk_size)
                    msg = self.rs_correct_errata(msg, synd, err_pos)
                except:
                    pass
            
            decoded.extend(msg[:255 - self.nsym])
        
        while len(decoded) > 0 and decoded[-1] == 0:
            decoded.pop()
        
        return bytes(decoded)


class WuYinCodec:
    def __init__(self, use_rs=False, rs_nsym=10):
        self.chinese_pentatonic = [0, 2, 4, 7, 9]
        self.octaves = 3
        self.notes_per_octave = 5
        self.total_notes = self.octaves * self.notes_per_octave
        
        self.base_freq = 130.81
        self.sample_rate = 44100
        self.note_duration = 0.15
        self.silence_duration = 0.03
        
        self.preamble_note_count = 5
        self.ending_note_count = 3
        self.preamble_note = 7
        self.ending_note = 7
        
        self.bits_per_note = self._calculate_bits_per_note()
        self.notes_per_char = self._calculate_notes_per_char()
        
        self.note_freqs = self._generate_note_frequencies()
        
        self.use_rs = use_rs
        self.rs_nsym = rs_nsym
        if use_rs:
            self.rs = ReedSolomon(nsym=rs_nsym)
    
    def _generate_note_frequencies(self):
        freqs = []
        for octave in range(self.octaves):
            for semitone in self.chinese_pentatonic:
                freq = self.base_freq * (2 ** octave) * (2 ** (semitone / 12))
                freqs.append(freq)
        return freqs
    
    def _calculate_bits_per_note(self):
        return self.total_notes.bit_length() - 1
    
    def _calculate_notes_per_char(self):
        return (7 + self.bits_per_note - 1) // self.bits_per_note
    
    def apply_adsr(self, signal, duration):
        n = len(signal)
        
        attack = 0.05
        decay = 0.1
        sustain = 0.7
        release = 0.15
        
        attack_end = int(attack * n)
        decay_end = attack_end + int(decay * n)
        sustain_end = decay_end + int(sustain * n)
        
        envelope = np.ones(n)
        
        if attack_end > 0:
            envelope[:attack_end] = np.linspace(0, 1, attack_end)
        if decay_end > attack_end:
            envelope[attack_end:decay_end] = np.linspace(1, 0.8, decay_end - attack_end)
        if sustain_end > decay_end:
            envelope[decay_end:sustain_end] = 0.8
        if n > sustain_end:
            envelope[sustain_end:] = np.linspace(0.8, 0, n - sustain_end)
        
        return signal * envelope
    
    def generate_tone(self, frequency, duration):
        t = np.linspace(0, duration, int(self.sample_rate * duration), False)
        tone = 0.6 * np.sin(2 * np.pi * frequency * t)
        tone += 0.25 * np.sin(2 * np.pi * frequency * 2 * t)
        tone += 0.1 * np.sin(2 * np.pi * frequency * 3 * t)
        tone = self.apply_adsr(tone, duration)
        return tone
    
    def text_to_notes(self, text):
        notes = []
        for char in text:
            ascii_val = ord(char)
            char_notes = []
            remaining = ascii_val
            for _ in range(self.notes_per_char):
                note_idx = remaining % self.total_notes
                char_notes.append(note_idx)
                remaining = remaining // self.total_notes
            char_notes.reverse()
            notes.extend(char_notes)
        return notes
    
    def notes_to_text(self, notes):
        text = []
        for i in range(0, len(notes), self.notes_per_char):
            char_notes = notes[i:i + self.notes_per_char]
            if len(char_notes) < self.notes_per_char:
                break
            ascii_val = 0
            for note_idx in char_notes:
                ascii_val = ascii_val * self.total_notes + note_idx
            if 0 <= ascii_val <= 127:
                text.append(chr(ascii_val))
        return ''.join(text)
    
    def notes_to_audio(self, notes):
        audio = []
        
        for _ in range(self.preamble_note_count):
            freq = self.note_freqs[self.preamble_note]
            tone = self.generate_tone(freq, self.note_duration)
            audio.append(tone)
            silence = np.zeros(int(self.sample_rate * self.silence_duration))
            audio.append(silence)
        
        for note_idx in notes:
            freq = self.note_freqs[note_idx]
            tone = self.generate_tone(freq, self.note_duration)
            audio.append(tone)
            silence = np.zeros(int(self.sample_rate * self.silence_duration))
            audio.append(silence)
        
        for _ in range(self.ending_note_count):
            freq = self.note_freqs[self.ending_note]
            tone = self.generate_tone(freq, self.note_duration)
            audio.append(tone)
            silence = np.zeros(int(self.sample_rate * self.silence_duration))
            audio.append(silence)
        
        return np.concatenate(audio)
    
    def text_to_audio(self, text):
        notes = self.text_to_notes(text)
        audio = self.notes_to_audio(notes)
        return (self.sample_rate, (audio * 32767).astype(np.int16))
    
    def save_audio(self, filename, sample_rate, audio):
        wav.write(filename, sample_rate, audio)
    
    def load_audio(self, filename):
        sample_rate, audio = wav.read(filename)
        if len(audio.shape) > 1:
            audio = audio.mean(axis=1)
        audio = audio.astype(np.float32) / 32767.0
        return sample_rate, audio
    
    def find_note_boundaries(self, audio):
        threshold = 0.02
        min_note_samples = int(0.04 * self.sample_rate)
        
        is_silent = np.abs(audio) < threshold
        boundaries = []
        in_note = False
        note_start = 0
        silence_count = 0
        min_silence = int(0.008 * self.sample_rate)
        
        for i, silent in enumerate(is_silent):
            if not silent and not in_note:
                note_start = i
                in_note = True
                silence_count = 0
            elif silent and in_note:
                silence_count += 1
                if silence_count >= min_silence:
                    if i - silence_count - note_start >= min_note_samples:
                        boundaries.append((note_start, i - silence_count))
                    in_note = False
                    silence_count = 0
        
        if in_note and len(audio) - note_start >= min_note_samples:
            boundaries.append((note_start, len(audio)))
        
        return boundaries
    
    def detect_note(self, audio_segment):
        n = len(audio_segment)
        if n < 100:
            return -1
        
        fft_result = fft(audio_segment)
        freqs = np.fft.fftfreq(n, 1 / self.sample_rate)
        magnitudes = np.abs(fft_result)
        
        positive_freqs = freqs[:n // 2]
        positive_mags = magnitudes[:n // 2]
        
        if len(positive_mags) == 0:
            return -1
        
        peak_idx = np.argmax(positive_mags)
        peak_freq = positive_freqs[peak_idx]
        
        if peak_freq < 80 or peak_freq > 8000:
            return -1
        
        min_diff = float('inf')
        best_note = -1
        for i, freq in enumerate(self.note_freqs):
            diff = abs(peak_freq - freq)
            if diff < min_diff:
                min_diff = diff
                best_note = i
        
        if min_diff > 80:
            return -1
        return best_note
    
    def audio_to_notes(self, sample_rate, audio):
        boundaries = self.find_note_boundaries(audio)
        
        if len(boundaries) < self.preamble_note_count + self.ending_note_count:
            return []
        
        preamble_valid = True
        for i in range(self.preamble_note_count):
            start, end = boundaries[i]
            segment = audio[start:end]
            note_idx = self.detect_note(segment)
            if note_idx != self.preamble_note:
                preamble_valid = False
                break
        
        if not preamble_valid:
            return []
        
        data_boundaries = boundaries[self.preamble_note_count:-self.ending_note_count]
        
        notes = []
        for start, end in data_boundaries:
            segment = audio[start:end]
            note_idx = self.detect_note(segment)
            if note_idx != -1:
                notes.append(note_idx)
        
        return notes
    
    def audio_to_text(self, sample_rate, audio):
        notes = self.audio_to_notes(sample_rate, audio)
        return self.notes_to_text(notes)
    
    def file_to_base64(self, filepath):
        with open(filepath, 'rb') as f:
            return base64.b64encode(f.read()).decode('utf-8')
    
    def base64_to_file(self, b64_string, filepath):
        with open(filepath, 'wb') as f:
            f.write(base64.b64decode(b64_string))
    
    def apply_rs_to_base64(self, b64_string):
        b64_bytes = b64_string.encode('utf-8')
        rs_encoded = self.rs.encode(b64_bytes)
        return base64.b64encode(rs_encoded).decode('utf-8')
    
    def remove_rs_from_base64(self, b64_string):
        rs_encoded = base64.b64decode(b64_string)
        rs_decoded = self.rs.decode(rs_encoded)
        return rs_decoded.decode('utf-8')
    
    def file_to_audio(self, filepath, output_file='output.wav'):
        b64_string = self.file_to_base64(filepath)
        if self.use_rs:
            b64_string = self.apply_rs_to_base64(b64_string)
        sample_rate, audio = self.text_to_audio(b64_string)
        self.save_audio(output_file, sample_rate, audio)
        return output_file
    
    def audio_to_file(self, audio_filepath, output_file):
        sample_rate, audio = self.load_audio(audio_filepath)
        b64_string = self.audio_to_text(sample_rate, audio)
        if self.use_rs:
            b64_string = self.remove_rs_from_base64(b64_string)
        self.base64_to_file(b64_string, output_file)
        return output_file
    
    def wav_to_ogg(self, wav_file, ogg_file, bitrate='96k'):
        try:
            cmd = ['ffmpeg', '-i', wav_file, '-acodec', 'libvorbis', '-b:a', bitrate, '-y', ogg_file]
            result = subprocess.run(cmd, capture_output=True, text=True, check=True)
            return True
        except subprocess.CalledProcessError as e:
            print(f"ffmpeg 压缩错误: {e.stderr}")
            return False
        except FileNotFoundError:
            print("错误: 未找到 ffmpeg，请确保已安装 ffmpeg 并添加到 PATH")
            return False
    
    def ogg_to_wav(self, ogg_file, wav_file):
        try:
            cmd = ['ffmpeg', '-i', ogg_file, '-y', wav_file]
            result = subprocess.run(cmd, capture_output=True, text=True, check=True)
            return True
        except subprocess.CalledProcessError as e:
            print(f"ffmpeg 解压错误: {e.stderr}")
            return False
        except FileNotFoundError:
            print("错误: 未找到 ffmpeg，请确保已安装 ffmpeg 并添加到 PATH")
            return False
    
    def file_to_audio_compressed(self, filepath, output_file='output.ogg', bitrate='96k'):
        temp_wav = tempfile.NamedTemporaryFile(suffix='.wav', delete=False)
        temp_wav.close()
        
        try:
            self.file_to_audio(filepath, temp_wav.name)
            if self.wav_to_ogg(temp_wav.name, output_file, bitrate):
                return output_file
            else:
                return None
        finally:
            try:
                os.unlink(temp_wav.name)
            except:
                pass
    
    def audio_compressed_to_file(self, audio_filepath, output_file):
        temp_wav = tempfile.NamedTemporaryFile(suffix='.wav', delete=False)
        temp_wav.close()
        
        try:
            if audio_filepath.lower().endswith('.ogg'):
                if not self.ogg_to_wav(audio_filepath, temp_wav.name):
                    return None
                self.audio_to_file(temp_wav.name, output_file)
            else:
                self.audio_to_file(audio_filepath, output_file)
            return output_file
        finally:
            try:
                os.unlink(temp_wav.name)
            except:
                pass


def main():
    if len(sys.argv) < 2:
        print("用法:")
        print("  文本编码: python wuyin.py encode <文本> [输出文件名]")
        print("  文本解码: python wuyin.py decode <输入文件名>")
        print("  文件编码: python wuyin.py encodefile <输入文件> [输出音频文件] [--ogg] [比特率] [--rs] [校验符号数]")
        print("  文件解码: python wuyin.py decodefile <输入音频文件> <输出文件> [--rs] [校验符号数]")
        print("说明:")
        print("  --ogg 选项可以将输出压缩为 ogg 格式，默认使用 96k 比特率")
        print("  --rs 选项使用 Reed-Solomon 纠错编码，默认使用 10 个校验符号")
        print("  decodefile 命令自动识别并支持 ogg 和 wav 格式输入")
        print("  注意：编码和解码必须使用相同的 --rs 参数！")
        print("示例:")
        print("  python wuyin.py encode \"Hello World!\" output.wav")
        print("  python wuyin.py decode output.wav")
        print("  python wuyin.py encodefile data.txt file_audio.wav")
        print("  python wuyin.py encodefile data.txt file_audio.ogg --ogg")
        print("  python wuyin.py encodefile data.txt file_audio.ogg --ogg 128k")
        print("  python wuyin.py encodefile data.txt file_audio.wav --rs")
        print("  python wuyin.py encodefile data.txt file_audio.wav --rs 15")
        print("  python wuyin.py decodefile file_audio.wav restored_data.txt")
        print("  python wuyin.py decodefile file_audio.ogg restored_data.txt")
        print("  python wuyin.py decodefile file_audio.wav restored_data.txt --rs")
        print("  python wuyin.py decodefile file_audio.wav restored_data.txt --rs 15")
        return
    
    command = sys.argv[1]
    codec = WuYinCodec()
    
    if command == 'encode':
        if len(sys.argv) < 3:
            print("错误: 请提供要编码的文本")
            return
        
        text = sys.argv[2]
        output_file = sys.argv[3] if len(sys.argv) > 3 else 'output.wav'
        
        sample_rate, audio = codec.text_to_audio(text)
        codec.save_audio(output_file, sample_rate, audio)
        notes = codec.text_to_notes(text)
        print(f"已成功编码文本到 {output_file}")
        print(f"编码信息: {len(text)} 字符 → {len(notes)} 音符")
        print(f"信息密度: 使用 {codec.octaves} 个八度, 共 {codec.total_notes} 个可用音符")
        print(f"前导序列: {codec.preamble_note_count} 个音符, 结尾标记: {codec.ending_note_count} 个音符")
    
    elif command == 'decode':
        if len(sys.argv) < 3:
            print("错误: 请提供要解码的音频文件名")
            return
        
        input_file = sys.argv[2]
        
        try:
            sample_rate, audio = codec.load_audio(input_file)
            text = codec.audio_to_text(sample_rate, audio)
            print(f"解码结果: {text}")
        except Exception as e:
            print(f"解码错误: {e}")
    
    elif command == 'encodefile':
        if len(sys.argv) < 3:
            print("错误: 请提供要编码的文件路径")
            return
        
        input_file = sys.argv[2]
        output_file = 'output.wav'
        use_ogg = False
        bitrate = '96k'
        use_rs = False
        rs_nsym = 10
        
        i = 3
        while i < len(sys.argv):
            arg = sys.argv[i]
            if arg == '--ogg':
                use_ogg = True
                i += 1
                if i < len(sys.argv) and not sys.argv[i].startswith('--'):
                    bitrate = sys.argv[i]
                    i += 1
            elif arg == '--rs':
                use_rs = True
                i += 1
                if i < len(sys.argv) and not sys.argv[i].startswith('--'):
                    try:
                        rs_nsym = int(sys.argv[i])
                        i += 1
                    except:
                        pass
            else:
                output_file = arg
                i += 1
        
        if use_ogg and not output_file.lower().endswith('.ogg'):
            output_file = output_file.rsplit('.', 1)[0] + '.ogg'
        
        codec = WuYinCodec(use_rs=use_rs, rs_nsym=rs_nsym)
        
        try:
            if use_ogg:
                temp_wav = tempfile.NamedTemporaryFile(suffix='.wav', delete=False)
                temp_wav.close()
                try:
                    codec.file_to_audio(input_file, temp_wav.name)
                    if not codec.wav_to_ogg(temp_wav.name, output_file, bitrate):
                        print("编码失败")
                        return
                finally:
                    try:
                        os.unlink(temp_wav.name)
                    except:
                        pass
            else:
                codec.file_to_audio(input_file, output_file)
            
            import os
            file_size = os.path.getsize(input_file)
            output_size = os.path.getsize(output_file)
            b64_string = codec.file_to_base64(input_file)
            if use_rs:
                b64_string = codec.apply_rs_to_base64(b64_string)
            notes = codec.text_to_notes(b64_string)
            print(f"已成功编码文件到 {output_file}")
            print(f"编码信息: {input_file} ({file_size} 字节)")
            if use_rs:
                print(f"纠错编码: Reed-Solomon, 校验符号: {rs_nsym}")
            if use_ogg:
                print(f"压缩格式: Ogg Vorbis, 比特率: {bitrate}")
            print(f"输出文件大小: {output_size} 字节")
            print(f"Base64 长度: {len(b64_string)} 字符 → {len(notes)} 音符")
            print(f"前导序列: {codec.preamble_note_count} 个音符, 结尾标记: {codec.ending_note_count} 个音符")
        except Exception as e:
            print(f"文件编码错误: {e}")
    
    elif command == 'decodefile':
        if len(sys.argv) < 4:
            print("错误: 请提供输入音频文件和输出文件路径")
            return
        
        input_audio = sys.argv[2]
        output_file = sys.argv[3]
        use_rs = False
        rs_nsym = 10
        
        i = 4
        while i < len(sys.argv):
            arg = sys.argv[i]
            if arg == '--rs':
                use_rs = True
                i += 1
                if i < len(sys.argv) and not sys.argv[i].startswith('--'):
                    try:
                        rs_nsym = int(sys.argv[i])
                        i += 1
                    except:
                        pass
            else:
                i += 1
        
        codec = WuYinCodec(use_rs=use_rs, rs_nsym=rs_nsym)
        
        try:
            temp_wav = tempfile.NamedTemporaryFile(suffix='.wav', delete=False)
            temp_wav.close()
            
            try:
                if input_audio.lower().endswith('.ogg'):
                    if not codec.ogg_to_wav(input_audio, temp_wav.name):
                        print("解码失败")
                        return
                    codec.audio_to_file(temp_wav.name, output_file)
                else:
                    codec.audio_to_file(input_audio, output_file)
                
                import os
                file_size = os.path.getsize(output_file)
                input_format = "OGG" if input_audio.lower().endswith('.ogg') else "WAV"
                print(f"已成功解码 {input_format} 音频到 {output_file}")
                if use_rs:
                    print(f"纠错解码: Reed-Solomon, 校验符号: {rs_nsym}")
                print(f"恢复文件大小: {file_size} 字节")
            finally:
                try:
                    os.unlink(temp_wav.name)
                except:
                    pass
        except Exception as e:
            print(f"文件解码错误: {e}")
    
    else:
        print(f"未知命令: {command}")


if __name__ == '__main__':
    main()

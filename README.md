# WuYin Codec - 五音编解码器

一个基于中国五声音阶的音频编解码器，可以将文本或文件编码为音频，也可以从音频解码恢复原始数据。支持 Reed-Solomon 纠错编码和 Ogg Vorbis 音频压缩。
> 大概是解决了传统的文本转音频编码方式太难听的问题（？
## 功能特性

- 文本编码/解码
- 文件编码/解码（支持 Base64 转换）
- Reed-Solomon 前向纠错编码
- Ogg Vorbis 音频压缩
- 可自定义的音频参数

## 安装依赖

```bash
pip install numpy scipy
```

需要安装 [FFmpeg](https://ffmpeg.org/) 来使用 Ogg 压缩功能。

## 使用方法

### 文本编解码

```bash
# 编码文本为音频
python wuyin.py encode "Hello World!" output.wav

# 从音频解码文本
python wuyin.py decode output.wav
```

### 文件编解码

```bash
# 编码文件为音频
python wuyin.py encodefile data.txt file_audio.wav

# 从音频解码文件
python wuyin.py decodefile file_audio.wav restored_data.txt
```

### Ogg 压缩

```bash
# 编码为 Ogg 格式（默认 96k 比特率）
python wuyin.py encodefile data.txt file_audio.ogg --ogg

# 编码为 Ogg 格式（自定义比特率）
python wuyin.py encodefile data.txt file_audio.ogg --ogg 128k

# 从 Ogg 解码（自动识别格式）
python wuyin.py decodefile file_audio.ogg restored_data.txt
```

### Reed-Solomon 纠错编码

```bash
# 使用 RS 编码（默认 10 个校验符号）
python wuyin.py encodefile data.txt file_audio.wav --rs

# 使用 RS 编码（自定义 15 个校验符号）
python wuyin.py encodefile data.txt file_audio.wav --rs 15

# 同时使用 RS 编码和 Ogg 压缩
python wuyin.py encodefile data.txt file_audio.ogg --ogg --rs

# 使用 RS 解码（必须使用与编码相同的参数）
python wuyin.py decodefile file_audio.wav restored_data.txt --rs
python wuyin.py decodefile file_audio.wav restored_data.txt --rs 15
```

## 工作原理

### 编码流程
1. 文件 → Base64 字符串
2. （可选）应用 Reed-Solomon 纠错编码
3. Base64 字符串 → 五声音阶音符序列
4. 音符序列 → 音频（WAV 格式）
5. （可选）压缩为 Ogg Vorbis 格式

### 解码流程
1. （可选）从 Ogg 转换为 WAV
2. 音频 → 音符序列
3. 音符序列 → Base64 字符串
4. （可选）应用 Reed-Solomon 纠错解码
5. Base64 字符串 → 原始文件

## 参数说明

| 参数 | 默认值 | 说明 |
|------|--------|------|
| `base_freq` | 130.81 Hz (C3) | 基础音高 |
| `sample_rate` | 44100 Hz | 采样率 |
| `note_duration` | 0.15 秒 | 音符持续时间 |
| `silence_duration` | 0.03 秒 | 音符间静音 |
| `octaves` | 3 | 使用的八度数量 |
| `rs_nsym` | 10 | Reed-Solomon 校验符号数 |

## 注意事项

- 编码和解码必须使用相同的参数（特别是 `--rs` 参数）
- Reed-Solomon 编码会增加数据量，但可以提高容错能力
- Ogg 压缩可以显著减小文件大小
- 确保 FFmpeg 已正确安装并添加到 PATH 中

## 许可证

MIT License

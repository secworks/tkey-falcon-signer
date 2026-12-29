// Command falcon-sign signs files on a Tillitis TKey or runs a hardware self-test.
package main

import (
	"bytes"
	"encoding/binary"
	"encoding/hex"
	"flag"
	"fmt"
	"io"
	"log"
	"os"
	"os/exec"
	"slices"
	"time"

	"github.com/tillitis/tkeyclient"
)

const (
	publicKeySize  = 1 + 512*14/8
	signatureSize  = 666
	maxMessageSize = 4096
)

type command struct {
	code byte
	size tkeyclient.CmdLen
}

func (c command) Code() byte                    { return c.code }
func (c command) CmdLen() tkeyclient.CmdLen     { return c.size }
func (c command) Endpoint() tkeyclient.Endpoint { return tkeyclient.DestApp }
func (c command) String() string                { return fmt.Sprintf("Falcon command 0x%02x", c.code) }

type session struct {
	device interface {
		Write([]byte) error
		ReadFrame(tkeyclient.Cmd, int) ([]byte, tkeyclient.FramingHdr, error)
	}
	id int
}

func (s *session) send(code byte, size tkeyclient.CmdLen, data []byte) error {
	s.id = (s.id + 1) % 4
	frame, err := tkeyclient.NewFrameBuf(command{code, size}, s.id)
	if err != nil {
		return err
	}
	if len(data) > len(frame)-2 {
		return fmt.Errorf("payload too large for command %#x", code)
	}
	copy(frame[2:], data)
	return s.device.Write(frame)
}

func (s *session) read(code byte, size tkeyclient.CmdLen) ([]byte, error) {
	frame, _, err := s.device.ReadFrame(command{code, size}, s.id)
	if err != nil {
		return nil, err
	}
	return frame[2:], nil
}

func (s *session) status(code byte) error {
	payload, err := s.read(code, tkeyclient.CmdLen4)
	if err != nil {
		return err
	}
	if payload[0] != 0 {
		return fmt.Errorf("command response %#x returned status %d", code, payload[0])
	}
	return nil
}

func (s *session) readChunks(code byte, size int, hasStatus bool) ([]byte, error) {
	result := make([]byte, 0, size)
	for len(result) < size {
		chunk, err := s.read(code, tkeyclient.CmdLen128)
		if err != nil {
			return nil, err
		}
		if hasStatus {
			if chunk[0] != 0 {
				return nil, fmt.Errorf("signing returned status %d", chunk[0])
			}
			chunk = chunk[1:]
		}
		remaining := size - len(result)
		if len(chunk) > remaining {
			for _, padding := range chunk[remaining:] {
				if padding != 0 {
					return nil, fmt.Errorf("nonzero padding in response %#x", code)
				}
			}
			chunk = chunk[:remaining]
		}
		result = append(result, chunk...)
	}
	return result, nil
}

func (s *session) timings() (uint32, uint32, error) {
	if err := s.send(0x0d, tkeyclient.CmdLen1, nil); err != nil {
		return 0, 0, err
	}
	data, err := s.read(0x0e, tkeyclient.CmdLen32)
	if err != nil {
		return 0, 0, err
	}
	return binary.LittleEndian.Uint32(data[:4]), binary.LittleEndian.Uint32(data[4:8]), nil
}

// signerUSS adds the optional raw user USS to the fixed signing prefix.
func signerUSS(userUSS []byte) []byte {
	const prefix = "tkey-falcon-signer:v1:falcon-padded-512\x00"
	return append([]byte(prefix), userUSS...)
}

func run(port, app, benchmark, ussFile string, use func(*session, []byte) error) error {
	tkeyclient.SilenceLogging()
	device := tkeyclient.New()
	if err := device.Connect(port, tkeyclient.NoRemoteClose()); err != nil {
		return fmt.Errorf("open TKey: %w", err)
	}
	defer device.Close()

	firmwareActive, err := device.FirmwareActive()
	if err != nil {
		return fmt.Errorf("probe TKey firmware: %w", err)
	}
	if firmwareActive {
		log.Printf("Loading %s onto the TKey", app)
		var userUSS []byte
		switch ussFile {
		case "":
		case "-":
			userUSS, err = io.ReadAll(os.Stdin)
		default:
			userUSS, err = os.ReadFile(ussFile)
		}
		if err != nil {
			clear(userUSS)
			return fmt.Errorf("read USS: %w", err)
		}
		uss := signerUSS(userUSS)
		clear(userUSS)
		err = device.LoadAppFromFile(app, uss)
		clear(uss)
		if err != nil {
			return fmt.Errorf("load TKey app: %w", err)
		}
		log.Print("TKey app loaded. The LED is yellow during key generation")
	} else {
		log.Print("An app is already running on the TKey. Checking its identity")
	}
	if benchmark != "" {
		device.SetReadTimeoutNoErr(300)
	} else {
		device.SetReadTimeoutNoErr(120)
	}
	s := session{device: device}
	if err := s.send(0x09, tkeyclient.CmdLen1, nil); err != nil {
		return fmt.Errorf("request app identity: %w", err)
	}
	identity, err := s.read(0x0a, tkeyclient.CmdLen32)
	if err != nil {
		return fmt.Errorf("read app identity: %w", err)
	}
	if benchmark != "" {
		return runBenchmark(&s, identity, benchmark)
	}
	if string(identity[:8]) != "tk1 flcn" || binary.LittleEndian.Uint32(identity[8:12]) != 4 {
		return fmt.Errorf("unexpected app identity %q version %d; reconnect the TKey to load build/tkey-falcon-signer.bin", identity[:8], binary.LittleEndian.Uint32(identity[8:12]))
	}
	log.Print("Falcon-512 app ready (flcn version 4)")
	keygenMS, _, err := s.timings()
	if err != nil {
		return fmt.Errorf("read key generation time: %w", err)
	}
	if firmwareActive {
		fmt.Printf("Key pair generated on the TKey: %d ms\n", keygenMS)
	} else {
		fmt.Printf("Key generation at app startup: %d ms\n", keygenMS)
	}

	if err := s.send(0x01, tkeyclient.CmdLen1, nil); err != nil {
		return fmt.Errorf("request public key: %w", err)
	}
	publicKey, err := s.readChunks(0x02, publicKeySize, false)
	if err != nil {
		return fmt.Errorf("read public key: %w", err)
	}

	return use(&s, publicKey)
}

func (s *session) sign(message []byte) ([]byte, error) {
	if len(message) < 1 || len(message) > maxMessageSize {
		return nil, fmt.Errorf("message must contain 1 to %d bytes", maxMessageSize)
	}

	var messageSize [4]byte
	binary.LittleEndian.PutUint32(messageSize[:], uint32(len(message)))
	if err := s.send(0x03, tkeyclient.CmdLen32, messageSize[:]); err != nil {
		return nil, fmt.Errorf("send message size: %w", err)
	}
	if err := s.status(0x04); err != nil {
		return nil, fmt.Errorf("acknowledge message size: %w", err)
	}
	for remaining := message; len(remaining) != 0; {
		count := min(127, len(remaining))
		if err := s.send(0x05, tkeyclient.CmdLen128, remaining[:count]); err != nil {
			return nil, fmt.Errorf("send message block: %w", err)
		}
		if err := s.status(0x06); err != nil {
			return nil, fmt.Errorf("acknowledge message block: %w", err)
		}
		remaining = remaining[count:]
	}

	if err := s.send(0x07, tkeyclient.CmdLen1, nil); err != nil {
		return nil, fmt.Errorf("request signature: %w", err)
	}
	log.Print("Touch the TKey when the LED flashes green")
	signature, err := s.readChunks(0x08, signatureSize, true)
	if err != nil {
		return nil, fmt.Errorf("read signature: %w", err)
	}

	return signature, nil
}

func selfTest(s *session, publicKey []byte, verifier string) error {
	fmt.Printf("Public key (%d bytes, hex): %x\n", len(publicKey), publicKey)
	// More than one data frame, with a partial final frame.
	message := bytes.Repeat([]byte("Tillitis TKey Falcon-512 hardware test\n"), 7)
	signature, err := s.sign(message)
	if err != nil {
		return err
	}

	_, signingMS, err := s.timings()
	if err != nil {
		return fmt.Errorf("read signing time: %w", err)
	}
	fmt.Printf("Signing on the TKey: %d ms\n", signingMS)
	fmt.Printf("Signature (%d bytes, hex): %x\n", len(signature), signature)

	verify := exec.Command(verifier)
	verify.Stdin = bytes.NewReader(bytes.Join([][]byte{publicKey, signature, message}, nil))
	verify.Stdout = os.Stdout
	verify.Stderr = os.Stderr
	if err := verify.Run(); err != nil {
		return fmt.Errorf("host verification: %w", err)
	}
	return nil
}

// Read only enough data to detect an oversized input file.
func readMessage(path string) ([]byte, error) {
	file, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer file.Close()
	info, err := file.Stat()
	if err != nil {
		return nil, err
	}
	if !info.Mode().IsRegular() {
		return nil, fmt.Errorf("%s is not a regular file", path)
	}
	return io.ReadAll(io.LimitReader(file, maxMessageSize+1))
}

// Save the public key once. Allow a repeat run only if the key matches.
func savePublicKey(path string, key []byte) error {
	err := writeNew(path, key)
	if !os.IsExist(err) {
		return err
	}
	existing, err := readMessage(path)
	if err != nil {
		return err
	}
	if !bytes.Equal(existing, key) {
		return fmt.Errorf("public key in %s differs from the TKey key", path)
	}
	return nil
}

// Use exclusive creation so a repeated invocation never overwrites output.
func writeNew(path string, data []byte) error {
	file, err := os.OpenFile(path, os.O_WRONLY|os.O_CREATE|os.O_EXCL, 0644)
	if err != nil {
		return err
	}
	_, writeErr := file.Write(data)
	closeErr := file.Close()
	if writeErr != nil {
		return writeErr
	}
	return closeErr
}

func formatOutput(data []byte, format string) ([]byte, error) {
	switch format {
	case "raw":
		return data, nil
	case "hex":
		text := make([]byte, hex.EncodedLen(len(data))+1)
		hex.Encode(text[:len(text)-1], data)
		text[len(text)-1] = '\n'
		return text, nil
	default:
		return nil, fmt.Errorf("unsupported output format %q (use raw or hex)", format)
	}
}

func signInputs(s *session, key []byte, publicKeyPath string, paths []string, stdin io.Reader, publicKeyFormat, signatureFormat string) error {
	publicKeyData, err := formatOutput(key, publicKeyFormat)
	if err != nil {
		return fmt.Errorf("format public key: %w", err)
	}
	if err := savePublicKey(publicKeyPath, publicKeyData); err != nil {
		return fmt.Errorf("save public key: %w", err)
	}
	fmt.Printf("Public key: %s\n", publicKeyPath)
	for _, path := range paths {
		output := path + ".sig"
		if path == "-" {
			output = "stdin.sig"
		}
		if _, err := os.Lstat(output); err == nil {
			return fmt.Errorf("signature already exists: %s", output)
		} else if !os.IsNotExist(err) {
			return err
		}
		input := path
		var message []byte
		var err error
		if path == "-" {
			input = "standard input"
			message, err = io.ReadAll(io.LimitReader(stdin, maxMessageSize+1))
		} else {
			message, err = readMessage(path)
		}
		if err != nil {
			return fmt.Errorf("read %s: %w", input, err)
		}

		log.Printf("Signing %s", input)
		signature, err := s.sign(message)
		if err != nil {
			return fmt.Errorf("sign %s: %w", input, err)
		}
		signatureData, err := formatOutput(signature, signatureFormat)
		if err != nil {
			return fmt.Errorf("format signature: %w", err)
		}
		if err := writeNew(output, signatureData); err != nil {
			return fmt.Errorf("save signature: %w", err)
		}
		fmt.Printf("Signature: %s\n", output)
	}
	return nil
}

// Read and report one benchmark batch. Timing takes place entirely on the device.
func runBenchmark(s *session, identity []byte, variant string) error {
	if len(identity) < 12 || string(identity[:8]) != "tk1 nbnc" ||
		binary.LittleEndian.Uint32(identity[8:12]) != 1 {
		return fmt.Errorf("unexpected benchmark app identity, reconnect the TKey to load %s", variant)
	}

	if err := s.send(0x0d, tkeyclient.CmdLen1, nil); err != nil {
		return fmt.Errorf("start signing benchmark: %w", err)
	}
	data, err := s.read(0x0e, tkeyclient.CmdLen32)
	if err != nil {
		return fmt.Errorf("read signing benchmark: %w", err)
	}
	if len(data) != 31 || data[0] != 0 || data[1] != 7 || data[2] != 128 {
		return fmt.Errorf("benchmark failed or returned an invalid response")
	}
	samples := make([]uint32, data[1])
	for i := range samples {
		start := 3 + 4*i
		samples[i] = binary.LittleEndian.Uint32(data[start : start+4])
	}
	fmt.Printf("%s: %d signatures of %d bytes\n", variant, len(samples), data[2])
	fmt.Printf("Per signature (ms): %v\n", samples)
	slices.Sort(samples)
	fmt.Printf("Median %d ms, min %d ms, max %d ms\n",
		samples[len(samples)/2], samples[0], samples[len(samples)-1])
	return nil
}

// timestampWriter prefixes each log entry with a local date and time.
type timestampWriter struct {
	output io.Writer
}

func (w timestampWriter) Write(message []byte) (int, error) {
	prefix := time.Now().Format(time.DateTime) + " "
	written, err := fmt.Fprintf(w.output, "%s%s", prefix, message)
	return max(0, written-len(prefix)), err
}

func main() {
	log.SetFlags(0)
	log.SetOutput(timestampWriter{output: os.Stderr})

	port := flag.String("port", "", "TKey serial port")
	app := flag.String("app", "build/tkey-falcon-signer.bin", "Falcon device app image")
	publicKey := flag.String("public-key", "falcon-public.key", "file for the raw Falcon public key")
	publicKeyFormat := flag.String("public-key-format", "raw", "public key file format: raw or hex")
	signatureFormat := flag.String("signature-format", "raw", "signature file format: raw or hex")
	benchmark := flag.String("benchmark", "", "run the fndsa device signing benchmark")
	self := flag.Bool("self-test", false, "run the hardware self-test instead of signing files")
	loadOnly := flag.Bool("load-only", false, "load or check the Falcon app, then exit")
	verifier := flag.String("verifier", "build/verify-hardware", "host verification executable for the self-test")
	ussFile := flag.String("uss-file", "", "append raw USS bytes at app load (FILE or - for stdin)")
	flag.Usage = func() {
		fmt.Fprintln(flag.CommandLine.Output(), "Usage: falcon-sign [options] INPUT [INPUT ...]")
		fmt.Fprintln(flag.CommandLine.Output(), "       falcon-sign [options] -self-test")
		fmt.Fprintln(flag.CommandLine.Output(), "       falcon-sign [options] -load-only")
		fmt.Fprintln(flag.CommandLine.Output(), "       falcon-sign [options] -benchmark fndsa")
		fmt.Fprintln(flag.CommandLine.Output(), "Use - to sign standard input and write stdin.sig.")
		flag.PrintDefaults()
	}
	flag.Parse()
	if *benchmark != "" {
		if *benchmark != "fndsa" || *self || *loadOnly || flag.NArg() != 0 {
			flag.Usage()
			os.Exit(2)
		}
		if *app == "build/tkey-falcon-signer.bin" {
			*app = "build/benchmark-" + *benchmark + ".bin"
		}
	} else if (*self && *loadOnly) || (!*self && !*loadOnly && flag.NArg() == 0) ||
		((*self || *loadOnly) && flag.NArg() != 0) {
		flag.Usage()
		os.Exit(2)
	}
	if !validOutputFormat(*publicKeyFormat) || !validOutputFormat(*signatureFormat) {
		flag.Usage()
		os.Exit(2)
	}
	if *ussFile == "-" {
		for _, path := range flag.Args() {
			if path == "-" {
				log.Fatal("use a file for the USS or the message when the other is read from stdin")
			}
		}
	}
	if err := run(*port, *app, *benchmark, *ussFile, func(s *session, key []byte) error {
		if *loadOnly {
			return nil
		}
		if *self {
			return selfTest(s, key, *verifier)
		}
		return signInputs(s, key, *publicKey, flag.Args(), os.Stdin, *publicKeyFormat, *signatureFormat)
	}); err != nil {
		log.Fatal(err)
	}
}

func validOutputFormat(format string) bool {
	return format == "raw" || format == "hex"
}
